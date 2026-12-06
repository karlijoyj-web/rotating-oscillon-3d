"""Rebuild the periodic backgrounds, spectra, signed currents and controls."""

import argparse
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from threadpoolctl import threadpool_limits

from background import PERIOD, archived_cycles, free_return, return_series, solve, verify
from floquet import analyze, controls, damping
from outgoing import mode_current, pole
from spin import coefficients, compile_trace, evolve, launch


def write_csv(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(output):
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise ValueError("Choose an empty output directory")
    main = (40, 0.125, 31)
    backgrounds = {}
    summaries = []
    cases = [(r, h, 31) for r in (32, 40, 48) for h in (0.25, 0.125)]
    cases += [(40, 0.25, k) for k in (7, 15, 47)] + [(40, 0.125, 47), (40, 0.0625, 47)]
    for case in cases:
        r, a = backgrounds[case] = solve(*case)
        value = verify(r, a)
        assert value["return_core"] < 1e-3 and value["fundamental_core_fraction"] > 0.99
        summaries.append(value)
    write_csv(output/"backgrounds.csv", summaries)
    r, a = backgrounds[main]
    np.savetxt(output/"periodic-core.csv", np.column_stack([r,a]), delimiter=",", fmt="%.13g",
               header="r,"+",".join(f"u{k}" for k in range(1, 2*a.shape[1], 2)), comments="")

    matrix_cases = [(r,h,31,round(32/h),w,2,4) for r in (32,40,48)
                    for h in (0.25,0.125) for w in (0,8)]
    matrix_cases += [(*main,s,8,2,4) for s in (128,512,1024)]
    matrix_cases += [(40,0.125,47,512,8,2,4),(40,0.0625,47,512,8,2,4),(*main,512,8,2,2)]
    matrix_cases += [(*main,256,w,g,4) for w,g in ((8,1),(8,4),(12,2),(16,2))]
    matrices, full_spectra, vectors = [], [], {}
    for R,h,k,steps,width,g,order in matrix_cases:
        r, a = backgrounds[R,h,k]
        result, eig, vec = analyze(r,a,steps,width,g,order)
        matrices.append(result)
        if (R,h,k)==main and steps==256 and width in (0,8) and g==2 and order==4:
            vectors[width] = vec
            for value in eig:
                full_spectra.append({"sponge_width":width,"half_real":value.real,"half_imag":value.imag})
            if width==8:
                seed_s = np.log(complex(result["half_real"],result["half_imag"]))/(PERIOD/2)
    write_csv(output/"multipliers.csv",matrices)
    write_csv(output/"full-spectra.csv",full_spectra)

    # This radiation-boundary cross-check was added after finding the absorbing-layer mode.
    pole_cases = [(*main,22,0.125,k,4) for k in (2,4,6,8,12)]
    pole_cases += [(*main,22,h,8,4) for h in (0.25,0.0625,0.03125)]
    pole_cases += [(*main,R,0.0625,8,w) for R,w in ((15,4),(18,4),(26,4),(30,4),(22,0),(22,6))]
    pole_cases += [(R,0.125,31,22,0.0625,8,4) for R in (32,48)]
    pole_cases += [(40,0.0625,47,22,0.0625,12,4)]
    radiation = []
    for R,bh,k,match,h,bands,taper in pole_cases:
        r,a = backgrounds[R,bh,k]
        value,w = pole(r,a,match,h,bands,seed_s,taper)
        radiation.append(value)
        if (R,bh,match,h,bands,taper)==(40,0.125,22,0.03125,8,4):
            outgoing_current=mode_current(value,w)
    write_csv(output/"outgoing-poles.csv",radiation)

    trace_cases = [(R,0.125,31,256,w,"rotating",1,1,False) for R in (32,40,48) for w in (0,8)]
    trace_cases += [(*main,256,8,kind,sign,amp,fixed) for kind,sign,amp,fixed in (
        ("rotating",-1,1,False),("rotating",1,0.5,False),("standing",1,1,False),
        ("rotating",1,1,True),("eigenmode",1,1,False))]
    trace_cases += [(40,0.25,31,128,8,"rotating",1,1,False),
                    (*main,512,8,"rotating",1,1,False),(40,0.0625,47,512,8,"rotating",1,1,False)]
    traces=[]
    columns = ("J15","flux15","point_flux15","q2_15","J22","flux22","point_flux22","q2_22")
    with TemporaryDirectory() as temp:
        runner = compile_trace(temp)
        for R,h,k,steps,width,kind,sign,amp,frozen in trace_cases:
            r,a = backgrounds[R,h,k]
            v,g = coefficients(r,a,steps,width,frozen=frozen)
            y = launch(r,a,kind,amp,sign,vectors.get(width))
            rows = evolve(runner,r,v,g,y,beats=160)
            case = {"radius":R,"spacing":h,"harmonics":k,"half_steps":steps,
                    "sponge_width":width,"launch":kind,"handedness":sign,"amplitude":amp,
                    "frozen":int(frozen)}
            for beat,row in enumerate(rows):
                traces.append({**case,"beat":beat,"time":beat*PERIOD,**dict(zip(columns,row))})
    write_csv(output/"signed-traces.csv",traces)
    check = controls()
    check["outgoing_mode_current"] = outgoing_current
    check["archived_seed"] = archived_cycles()
    check["direct_return_32_beats"] = free_return(*backgrounds[40,0.125,47],32)
    # Post-protocol comparison: apply absorption to the spherical field itself.
    r, a = backgrounds[main]
    beats = [1, 16, 32, 64, 128, 160]
    check["spherical_boundary_release"] = {
        "reflecting": return_series(r, a, beats),
        "absorbing": return_series(r, a, beats, damping(r, 8)),
    }
    (output/"controls.json").write_text(json.dumps(check,indent=2)+"\n")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path,help="empty or new directory for the numerical records")
    with threadpool_limits(limits=1):
        run(parser.parse_args().output)
