"""Compare fresh rows for every launch with the archived field diagnostics."""
import argparse
from itertools import islice
from pathlib import Path
import tempfile

import numpy as np

from launch import recordings, replay, trace_path


def check(row, until, threads, folder):
    destination = folder / (row['trace']+'.csv')
    replay(row, destination, until, threads)
    with trace_path(row).open() as original:
        reference = np.genfromtxt(list(islice(original, until+2)), names=True, delimiter=',')
    result = np.genfromtxt(destination, names=True, delimiter=',')
    if result.dtype.names != reference.dtype.names or len(result) != until+1:
        raise ValueError(row['trace'])
    for name in result.dtype.names:
        # The reference writer prints energy and quadrupole components to four
        # decimals and spin to six. Thread reductions can change the last digit.
        tolerance = 2e-8
        if row['solver'] == 'primary':
            if name.startswith(('E_', 'Q')):
                tolerance = 1.01e-4
            elif name.startswith(('Lz_', 'q2')):
                tolerance = 1.01e-6
            else:
                tolerance = 2e-12
        np.testing.assert_allclose(result[name], reference[name], atol=tolerance, rtol=2e-8,
                                   err_msg=f"{row['trace']}/{name}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--until', type=int, default=2)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('names', nargs='*')
    args = parser.parse_args()
    runs = recordings()
    names = args.names or list(runs)
    with tempfile.TemporaryDirectory() as tmp:
        for name in names:
            check(runs[name], args.until, args.threads, Path(tmp))
    print(f'All recorded columns agree through time {args.until} for {len(names)} launches.')
