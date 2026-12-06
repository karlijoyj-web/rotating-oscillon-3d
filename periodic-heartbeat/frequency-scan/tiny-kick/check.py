"""Recompute the diagnostics from the archived traces and compare the numerical records."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from score import HERE


def equal(left,right):
    if isinstance(left,dict):
        return left.keys()==right.keys() and all(equal(v,right[k]) for k,v in left.items())
    if isinstance(left,list):
        return len(left)==len(right) and all(equal(a,b) for a,b in zip(left,right))
    if isinstance(left,(float,int)):
        return np.isclose(left,right,rtol=1e-8,atol=1e-10)
    return left==right


def main():
    saved=HERE/"results"
    receipt=json.loads((saved/"prefix.json").read_text())
    with gzip.open(saved/"tenth-n192.csv.gz","rb") as f:
        prefix=b"".join(f.readline() for _ in range(6002))
    if hashlib.sha256(prefix).hexdigest()!=receipt["first_6000_raw_sha256"]:
        raise ValueError("The original 192³ run and extended trace differ before 6,000")
    with tempfile.TemporaryDirectory() as tmp:
        out=Path(tmp)
        subprocess.run([sys.executable,"-B",str(HERE/"score.py"),str(out)],check=True,stdout=subprocess.DEVNULL)
        if not equal(json.loads((saved/"scores.json").read_text()),json.loads((out/"scores.json").read_text())):
            raise ValueError("Recomputed forecast or flux records differ")
        with (saved/"windows.csv").open() as a,(out/"windows.csv").open() as b:
            left,right=list(csv.DictReader(a)),list(csv.DictReader(b))
        if len(left)!=len(right):
            raise ValueError("Window counts differ")
        for x,y in zip(left,right):
            for key,value in x.items():
                if value!=y[key] and not np.isclose(float(value),float(y[key]),rtol=1e-8,atol=1e-10):
                    raise ValueError(f"Window measurement differs in {key}")
    print("Matched the original 6,000-unit trace, both grid comparisons, all windows and signed flux budgets.")


if __name__=="__main__":
    main()
