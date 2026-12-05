"""Recalculate the full-trace maxima, control checks, and two sphere balances."""
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read(folder, name):
    return np.genfromtxt(HERE/folder/name,delimiter=",",names=True)


def balance(d, radius, left=0, right=800, stride=1):
    a,b = [int(np.argmin(abs(d["t"]-v))) for v in (left,right)]
    take = np.arange(a,b+1,stride)
    if take[-1] != b:
        take = np.append(take,b)
    change = d[f"L{radius}"][b]-d[f"L{radius}"][a]
    flux = np.trapezoid(d[f"F{radius}"][take],d["t"][take])
    return change,flux


def main():
    with (HERE/"launches.csv").open() as stream:
        runs = list(csv.DictReader(stream))
    assert len(runs) == 15
    for r in runs:
        d = read("runs",r["file"])
        end,sample,steps = [float(r[k]) for k in ("end","sample","steps")]
        assert len(d) == 1+round(end/sample)
        expected = np.r_[0,np.arange(sample,end+sample/2,sample)-0.5/steps]
        np.testing.assert_allclose(d["t"],expected,rtol=0,atol=1e-7)
        for k in d.dtype.names:
            assert np.isfinite(d[k]).all()
        if float(r["kick"]) != 0:
            l = np.abs(d["L15"])
            j = l.argmax()
            print(f"{r['file']:24} initial {l[0]:.6f}  max {l[j]:.6f} at {d['t'][j]:.3f}"
                  f"  peak/start {l[j]/l[0]:.2f}  end {l[-1]:.6f}")
    early = [("reference",f"d3_3d_phi6_{n}.csv","Lz15") for n in ("l2","half")]
    early += [("runs",f"phi6-{n}.csv","L15")
              for n in ("base","wide","fine","fine-wide","refined","half")]
    for folder,name,col in early:
        d = read(folder,name)
        l = np.abs(d[col])
        k = int(np.argmin(abs(d["t"]-600)))
        fit = (d["t"] >= 200) & (d["t"] <= 600)
        rate = np.polyfit(d["t"][fit],np.log(l[fit]),1)[0]
        print(f"{name:24} growth by t={d['t'][k]:.2f} {l[k]/l[0]:6.2f}  rate 200-600 {rate:.5f}")
    base = read("runs","phi6-base.csv")
    mirrored = read("runs","phi6-mirror.csv")
    zero = read("runs","phi6-zero.csv")
    np.testing.assert_allclose(base["L15"],-mirrored["L15"],atol=1e-8,rtol=1e-8)
    assert max(abs(zero["L15"])) < 1e-12
    for label in ("base","refined"):
        dense = read("runs",f"phi6-{label}-flux.csv")
        sparse = read("runs",f"phi6-{label}.csv")
        for col in ("L15","L22","E15","E22"):
            np.testing.assert_allclose(dense[col][::8],sparse[col][:501],atol=1e-8,rtol=1e-8)
        for radius in (15,22):
            dl,f = balance(dense,radius)
            print(f"{label} R={radius} through t≈800: ΔL={dl:+.6f}  outward={f:+.6f}"
                  f"  residual={100*(dl+f)/abs(dl):+.2f}%")
    ref = read("reference","d3_3d_tmodel_l2.csv")
    x = ref["Lz15"]
    assert x[0] == max(x)
    for name in ("base","wide","fine","fine-wide","refined"):
        x = read("runs",f"tmodel-{name}.csv")["L15"]
        assert x[0] == max(x)
    p = read("reference","d3_3d_phi6_l2.csv")
    m = read("reference","d3_3d_phi6_mir.csv")
    common = min(len(p),len(m))
    assert np.array_equal(p["t"][:common],m["t"][:common])
    np.testing.assert_allclose(p["Lz15"][:common],-m["Lz15"][:common],atol=2e-6)


if __name__ == "__main__":
    main()
