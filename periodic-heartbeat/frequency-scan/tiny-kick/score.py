"""Score the predeclared late-time window and the separate measured-frequency test."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]


def clock(a):
    t, field = a["t"], a["center"]
    i = np.flatnonzero((field[:-1] <= 0) & (field[1:] > 0))
    crossing = t[i] - field[i]*np.diff(t)[i]/np.diff(field)[i]
    if len(crossing)<4:
        raise ValueError("Insufficient whole cycles in this window")
    return 2*np.pi*(len(crossing)-1)/(crossing[-1]-crossing[0])


def measure(trace, start, stop):
    a = trace[(trace["t"]>=start)&(trace["t"]<=stop)]
    t = a["t"]
    if len(t)<10 or t[0]-start>1.01 or stop-t[-1]>1.01:
        raise ValueError(f"Window {start} to {stop} lacks samples")
    span = t[-1]-t[0]
    result = dict(start=start, stop=stop, actual_start=t[0], actual_stop=t[-1], omega=clock(a),
                  center_rms=np.sqrt(np.mean(a["center"]**2)), energy15=np.mean(a["E15"]))
    for radius in (15,22):
        spin = a[f"L{radius}"]
        sign=1 if np.all(spin>0) else -1 if np.all(spin<0) else 0
        total = -a[f"F{radius}"]
        terms = {f"m{m}":-a[f"F{radius}_{m}"] for m in (2,4,6)}
        terms["residual"] = total-sum(terms.values())
        integral = {k:np.trapezoid(v,t) for k,v in terms.items()}
        normalized = {k:np.trapezoid(v/spin,t)/span if sign else None for k,v in terms.items()}
        m2 = integral["m2"]
        change = spin[-1]-spin[0]
        integrated_total = np.trapezoid(total,t)
        result[str(radius)] = dict(initial=spin[0],final=spin[-1],change=change,sign=sign,
                log_slope=np.polyfit(t-t.mean(),np.log(abs(spin)),1)[0] if sign else None,
                integrated_flux=integral, contributions_per_time=normalized,
                higher_fraction_of_m2=(m2-integrated_total)/m2 if m2 else None,
                higher_abs_over_m2=sum(abs(integral[k]) for k in ("m4","m6","residual"))/abs(m2) if m2 else None,
                closure=change-integrated_total,
                closure_over_m2=abs(change-integrated_total)/abs(m2) if m2 else None)
    return result


def series(trace, label):
    records=[]
    for width in (100,200):
        for mid in range(1500,int(trace["t"][-1]-width/2)+1,25):
            window=measure(trace,mid-width/2,mid+width/2)
            bulk=window["15"]
            records.append(dict(run=label, width=width, time=mid, omega=window["omega"],
                         center_rms=window["center_rms"], energy15=window["energy15"],
                         spin=(bulk["initial"]+bulk["final"])/2, sign=bulk["sign"], rate=bulk["log_slope"],
                         m2_rate=bulk["contributions_per_time"]["m2"],
                         m6_rate=bulk["contributions_per_time"]["m6"],
                         higher_fraction=bulk["higher_fraction_of_m2"],
                         higher_abs_R15=bulk["higher_abs_over_m2"],
                         higher_abs_R22=window["22"]["higher_abs_over_m2"]))
    return records


def crossing(records):
    results={}
    for width in (100,200):
        rows=[r for r in records if r["width"]==width]
        omega=np.array([r["omega"] for r in rows])
        indices=np.flatnonzero((omega[:-1]<.557)&(omega[1:]>=.557))
        out=dict(min_omega=min(omega),max_omega=max(omega),upcrossings=len(indices))
        if len(indices):
            i=indices[0]
            before,after=rows[i:i+2]
            frac=(.557-before["omega"])/(after["omega"]-before["omega"])
            out.update(time=before["time"]+frac*(after["time"]-before["time"]),
                       before=before, after=after)
        results[str(width)]=out
    return results


def load_trace(path, end):
    a=np.genfromtxt(path, names=True, delimiter=",")
    if len(a)!=end+1 or not np.isclose(a["t"][-1],end-.0625):
        raise ValueError(f"Incomplete trace {path.name}")
    if not np.all(np.diff(a["t"])>0) or not all(np.isfinite(a[name]).all() for name in a.dtype.names):
        raise ValueError("Trace has missing or unordered samples")
    return a


def zero_crossings(trace,radius):
    t,j=trace["t"],trace[f"L{radius}"]
    i=np.flatnonzero(j[:-1]*j[1:]<0)
    return (t[i]-j[i]*np.diff(t)[i]/np.diff(j)[i]).tolist()


def clock_sensitivity(trace, width):
    """Compare endpoint and least-squares zero-crossing clocks at unit strides."""
    t,field=trace["t"],trace["center"]
    left=np.flatnonzero((field[:-1]<=0)&(field[1:]>0))
    times=t[left]-field[left]*np.diff(t)[left]/np.diff(field)[left]
    mids=np.arange(1500,int(t[-1]-width/2)+1,dtype=float)
    lo=np.searchsorted(t[left],mids-width/2,side="left")
    hi=np.searchsorted(t[left+1],mids+width/2,side="right")
    if np.any(hi-lo<4):
        raise ValueError("Too few crossings for the clock sensitivity check")
    endpoint=2*np.pi*(hi-lo-1)/(times[hi-1]-times[lo])
    # Regress crossing time on cycle number with an intercept in each window.
    num=np.arange(len(times),dtype=float)
    sum_t=np.r_[0.,np.cumsum(times)]
    sum_nt=np.r_[0.,np.cumsum(num*times)]
    count=hi-lo
    cov=sum_nt[hi]-sum_nt[lo]-(lo+(count-1)/2)*(sum_t[hi]-sum_t[lo])
    ols=2*np.pi*count*(count**2-1)/(12*cov)
    result={}
    for name,omega in (("endpoints",endpoint),("linear_fit",ols)):
        hits=np.flatnonzero((omega[:-1]<.557)&(omega[1:]>=.557))
        result[name]={"min":min(omega),"max":max(omega),"first":None}
        if len(hits):
            i=hits[0]
            result[name]["first"]=mids[i]+(.557-omega[i])/(omega[i+1]-omega[i])
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path,help="Directory for the newly scored records")
    p.add_argument("--tiny192",type=Path,default=HERE/"results/tenth-n192.csv.gz")
    p.add_argument("--tiny256",type=Path,default=HERE/"results/tenth-n256.csv.gz")
    args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    rows=[]
    result={}
    runs=REPO/"isolated-spin/runs"
    for label,path,end in (("full192",runs/"m13_n192.csv",4500),
                           ("full256",runs/"m13_n256.csv",4500),
                           ("tenth192",args.tiny192,12000),("tenth256",args.tiny256,4500)):
        trace=load_trace(path,end)
        windows=series(trace,label)
        zeros={str(r):zero_crossings(trace,r) for r in (15,22)}
        first_sign = trace[trace["t"] < zeros["15"][0]] if zeros["15"] else trace
        peak=np.argmax(first_sign["L15"])
        result[label]=dict(initial_spin=trace["L15"][0],
                           early=measure(trace,500,1500), late=measure(trace,3500,4500),
                           crossing=crossing(windows), last_time=trace["t"][-1],
                           spin_zeros=zeros, positive_peak_time=first_sign["t"][peak],
                           positive_peak_spin=first_sign["L15"][peak])
        result[label]["unit_stride_clock"]={str(w):clock_sensitivity(trace,w) for w in (100,200)}
        if label=="tenth192":
            # The two prospective runs share this full saved prefix, including t=0.
            original=trace[:6001]
            result[label]["initial_run_crossing"]=crossing(series(original,label))
            result[label]["initial_run_last_spin"]=original["L15"][-1]
            result[label]["reversal_budget"]=measure(trace,5500,6000)
        if label=="full256":
            result[label]["previous_plateau"]=measure(trace,3500,4350)
        rows.extend(windows)
    with (args.output/"scores.json").open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")
    with (args.output/"windows.csv").open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for label,group in result.items():
        event=group["crossing"]["200"].get("time")
        when=f"{event:.1f}" if event is not None else "outside the record"
        print(f"{label}: late log slope {group['late']['15']['log_slope']:+.8f}, first crossing {when}")


if __name__=="__main__":
    main()
