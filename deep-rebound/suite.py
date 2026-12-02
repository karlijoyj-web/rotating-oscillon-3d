"""Replay the fixed run list in an empty directory. Each lane runs sequentially."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CASES = {
    'collisions': [('standard','merger',128,64,10),('wide','merger',144,72,10),
                   ('fine','merger',160,64,12)],
    'isolated': [('single','single',128,64,10),('matched','matched',128,64,10),
                 ('matched_wide','matched',144,72,10),('round','round',128,64,10)],
    'refine_collision': [('wide_fine','merger',180,72,12),('finer','merger',192,64,14)],
    'refine_single': [('matched_fine','matched',160,64,12)],
    'methods64': [('seven_ref64','merger',128,64,10,'seven','reference'),
                  ('iso64','merger',128,64,10,'isotropic','quadratic'),
                  ('iso_ref64','merger',128,64,10,'isotropic','reference'),
                  ('iso_ref64_fine','merger',160,64,12,'isotropic','reference')],
    'methods72': [('seven_ref72','merger',144,72,10,'seven','reference'),
                  ('iso72','merger',144,72,10,'isotropic','quadratic'),
                  ('iso_ref72','merger',144,72,10,'isotropic','reference'),
                  ('iso_ref72_fine','merger',180,72,12,'isotropic','reference')],
    'method_single': [('matched_iso','matched',128,64,10,'isotropic','quadratic')],
    'iso_refinement': [('iso64_fine','merger',160,64,12,'isotropic','quadratic'),
                       ('iso72_fine','merger',180,72,12,'isotropic','quadratic'),
                       ('iso96','merger',192,96,10,'isotropic','quadratic')],
}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('lane',choices=CASES);p.add_argument('directory',type=Path);p.add_argument('--threads',type=int,default=6)
    a=p.parse_args();a.directory.mkdir(parents=True,exist_ok=True)
    for name,kind,n,width,steps,*method in CASES[a.lane]:
        print('Running',name,flush=True)
        env={**os.environ,'OPENBLAS_NUM_THREADS':'1','VECLIB_MAXIMUM_THREADS':'1','OMP_WAIT_POLICY':'PASSIVE'}
        subprocess.run([sys.executable,'-B',str(HERE/'run.py'),kind,str(a.directory/(name+'.csv')),
                        '--n',str(n),'--width',str(width),'--steps',str(steps),'--threads',str(a.threads),
                        '--operator',method[0] if method else 'seven','--absorber',method[1] if method else 'quadratic'],
                       check=True,env=env)

