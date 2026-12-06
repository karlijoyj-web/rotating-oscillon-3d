"""Rebuild frequency scans and time-domain comparisons in a new directory."""
import argparse
import csv
import gzip
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PUBLISHED = HERE/"results"


def run(script, *args):
    subprocess.run([sys.executable, "-B", str(HERE/script), *map(str, args)], check=True)


def scans(out):
    for path in sorted(PUBLISHED.glob("*.jsonl")):
        records = [json.loads(line) for line in path.read_text().splitlines()]
        first = records[0]
        options = []
        for key in ("radius","boundary","spacing","harmonics","steps","match",
                    "pole_spacing","sidebands","taper","guess"):
            if first.get(key) is not None:
                options.extend(("--"+key.replace("_","-"), first[key]))
        yield ("scan.py", first["model"], out/path.name, *[r["omega"] for r in records], *options)


def time_checks(out):
    for path in sorted(PUBLISHED.glob("*-channels.csv")):
        with path.open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        freqs = list(dict.fromkeys(row["omega"] for row in rows))
        yield ("channels.py", rows[0]["model"], out/path.name, *freqs)
    for path in sorted(PUBLISHED.glob("*-propagation*.csv")):
        with path.open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        freqs = [row["omega"] for row in rows if row["beat"]=="0"]
        yield ("propagate.py", rows[0]["model"], out/path.name, *freqs,
               "--radius", rows[0]["radius"], "--spacing", rows[0]["spacing"],
               "--beats", max(int(row["beat"]) for row in rows))


def radial_controls(out):
    radial = out/"radial"
    radial.mkdir()
    return [("drift.py", model, radial/(name+".csv"), *args) for name,model,args in (
        ("mono-radial","monodromy",("--end",4500)),
        ("mono-radial-fine","monodromy",("--spacing",.05,"--dt",.0125,"--end",4500)),
        ("phi-radial","phi6",()),
        ("phi-radial-fine","phi6",("--spacing",.05,"--dt",.0125)),
        ("phi-radial-wide","phi6",("--radius",96,"--sponge",68)))]


def execute(task):
    run(*task)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, default=1, help="Simultaneous numerical runs")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    tasks = [*scans(out), *time_checks(out), *radial_controls(out)]
    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        list(executor.map(execute, tasks))
    radial = out/"radial"
    for path in sorted(radial.glob("*.csv")):
        with path.open("rb") as inp, path.with_suffix(".csv.gz").open("xb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as zipped:
                shutil.copyfileobj(inp, zipped)
    traces = [radial/(n+".csv.gz") for n in ("mono-radial-fine","phi-radial-fine","phi-radial-wide")]
    run("windows.py", out/"windows.csv", "--radial", *traces)
    run("compare.py", out, "--results", out)
    run("figure.py", out/"band-and-drift.png", "--results", out)


if __name__ == "__main__":
    main()
