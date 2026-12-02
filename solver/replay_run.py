"""Replay one archived launch. Supply a fresh output CSV so the input stays intact."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[1]

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('run',help='run name in launches.csv, without .csv')
    cli.add_argument('output',type=Path)
    cli.add_argument('--until',type=float,help='stop early, in simulation time units')
    args=cli.parse_args()
    with (ROOT/'solver'/'launches.csv').open() as stream:
        by_name={r['run']:r for r in csv.DictReader(stream)}
    if args.run not in by_name: cli.error('unknown run; see solver/launches.csv')
    row=by_name[args.run]
    end=float(row['end'])
    stop=end if args.until is None else args.until
    if not 0 <= stop <= end: cli.error(f'choose an end time in [0,{end:g}]')
    output=args.output.resolve()
    if output.exists(): cli.error(f'output exists: {output}')
    if not output.parent.is_dir(): cli.error('the output directory must exist')
    probe=row['solver']=='probe'
    source='osc3d_probe.c' if probe else 'osc3d.c'
    seed=ROOT/'seeds'/(row['seed']+'.bin')
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        executable=Path(temp)/'solver'
        partial=Path(temp)/'trace.csv'
        subprocess.run([os.environ.get('CC','cc'),'-O3','-std=gnu11','-pthread',
                        str(ROOT/'solver'/source),'-lm','-o',str(executable)],check=True)
        args=[str(executable),str(seed),row['N'],row['L'],row['dt'],str(stop),row['x0'],
              row['b'],row['v'],row['phase']]
        args+=['15','22',str(partial)] if probe else [str(partial),'-','1',row['single']]
        subprocess.run(args,check=True)
        os.link(partial,output)
    print(output)

if __name__=='__main__':
    main()
