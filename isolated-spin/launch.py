"""Replay a named entry from launches.csv, writing a new trace."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
PROFILES = {'m13': 'seed_m13_A110.dat', 'm12': 'seed_m12_A130.dat', 'w145': 'seed_wA145.dat'}


def recordings():
    with (HERE / 'launches.csv').open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    return {row['trace']: row for row in rows}


def trace_path(row):
    folder = 'reference' if row['solver'] == 'primary' else 'runs'
    return HERE / folder / (row['trace'] + '.csv')


def replay(row, destination, end, threads):
    if not 1 <= end <= int(row['end']) or not 1 <= threads <= 32:
        raise ValueError('Use a duration within the recording and 1 to 32 threads.')
    if destination.exists():
        raise FileExistsError(destination)
    if row['solver'] == 'independent':
        steps = round(1 / float(row['dt']))
        subprocess.run([sys.executable, '-B', str(HERE / 'replay.py'), row['seed'], row['kick'],
                        str(destination), '--n', row['n'], '--width', row['width'], '--steps',
                        str(steps), '--end', str(end), '--threads', str(threads)], check=True)
        return
    # The reference C program opens its output with "w". Isolate it and create
    # the requested output exclusively only after the evolution succeeds.
    with tempfile.TemporaryDirectory() as temporary:
        tmp = Path(temporary)
        binary = tmp / 'primary'
        reference = HERE / 'reference'
        subprocess.run([os.environ.get('CC', 'cc'), '-O3', str(reference / 'osc3d_lone_probe.c'),
                        '-lm', '-pthread', '-o', str(binary)], check=True)
        output = tmp / 'trace.csv'
        subprocess.run([str(binary), str(reference / PROFILES[row['seed']]), row['n'], row['width'],
                        row['dt'], str(end), row['kick'], row['breathing'], row['polar'],
                        str(output), str(threads)], check=True)
        with destination.open('xb') as stream:
            stream.write(output.read_bytes())


if __name__ == '__main__':
    runs = recordings()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('name', choices=runs)
    parser.add_argument('destination', type=Path)
    parser.add_argument('--until', type=int)
    parser.add_argument('--threads', default=7, type=int)
    args = parser.parse_args()
    run = runs[args.name]
    replay(run, args.destination, int(run['end']) if args.until is None else args.until, args.threads)
