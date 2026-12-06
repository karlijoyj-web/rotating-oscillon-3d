"""Check the recorded frequency ladder, boundary comparisons and same-radius currents."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from compare import HERE, column, curve, read_windows, upper_edge


def trace_groups(path):
    groups = defaultdict(list)
    for row in read_windows(path):
        groups[float(row["omega"])].append(row)
    return groups


def check(folder):
    for path in sorted(folder.glob("*.jsonl")):
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        for row in rows:
            if "error" in row:
                continue
            assert row["outgoing_residual"] < 1e-7
            assert row["fundamental_fraction"] > .85
    for radius in (32,40,48):
        w,r = curve(folder/f"mono-R{radius}.jsonl")
        assert len(w)==12 and w[0]==.5 and w[-1]==.58
        assert np.min(r[np.isfinite(r)]) > .0008
        near = r[w==.557].item()
        assert .00109 < near < .00117
    w,r = curve(folder/"mono-fine-window.jsonl")
    assert len(w)==15 and np.allclose(np.diff(w),.001) and np.min(r) > .001
    edges = [upper_edge(folder/f"{name}.jsonl") for name in
             ("phi-standing-32","phi-standingfine","phi-standing-48","phi-fine-window")]
    assert min(edges)>.78725 and max(edges)<.78732
    assert abs(upper_edge(folder/"phi-fine.jsonl")-edges[1]) < .0001
    for model in ("mono", "phi"):
        for w, rows in trace_groups(folder/f"{model}-channels.csv").items():
            rate = float(rows[0]["spin_rate"])
            assert abs(column(rows,"contribution").sum()-rate)<1e-8, (model,w)
        for w, rows in trace_groups(folder/f"{model}-propagation.csv").items():
            j, t = column(rows,"spin15"), column(rows,"time")
            late = len(j)//2
            fitted = np.polyfit(t[late:],np.log(j[late:]),1)[0]
            pole = float(rows[0]["pole_rate"])
            assert np.sign(fitted)==np.sign(pole) and abs(fitted-pole)<3e-5
            assert np.max(np.abs(j-j[0]+column(rows,"flux15")))/j[0] < 1e-5
        if model=="phi":
            fine = trace_groups(folder/"phi-propagation-fine.csv")
            assert float(fine[.787][0]["time_domain_rate"])>0>float(fine[.788][0]["time_domain_rate"])
    late = [r for r in read_windows(folder/"integrals.csv")
            if r["grid"]=="256" and r["radius"]=="40" and r["start"]=="3500"]
    assert len(late)==1
    predicted, observed = (float(late[0][k]) for k in ("predicted_spin_ratio","observed_mean_spin_ratio"))
    assert 2.55 < predicted < 2.65 and 1.03 < observed < 1.07
    for row in read_windows(folder/"turnover.csv"):
        crossing = float(row["first_crossing_time"])
        if row["grid"]=="180":
            assert float(row["first_downturn_time"]) < crossing and row["max_at_endpoint"]=="1"
        else:
            assert crossing < float(row["spin_max_time"]) and crossing < float(row["quadratic_max_time"])
    print(f"Standing-tail edges {min(edges):.7f} to {max(edges):.7f}.")
    print(f"Late spin ratios on 256³: periodic integral {predicted:.4f}, measured {observed:.4f}.")
    print("Outgoing currents, time-domain signs and archived clock comparisons passed.")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results",nargs="?",type=Path,default=HERE/"results")
    check(parser.parse_args().results)
