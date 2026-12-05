"""Repeat a named run with its recorded profile, grid, gauge and sampling."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

here=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('name')
parser.add_argument('output',type=Path)
args=parser.parse_args()
launch=here/'results'/args.name/'launch.json'
v=json.loads(launch.read_text())
profiles=[here.parent/'isolated-spin/reference/seed_wA145.dat',
          here.parent/'window-test/radial_dense/w_A145_seed.dat']
seed=next(p for p in profiles if hashlib.sha256(p.read_bytes()).hexdigest()==v['seed_sha256'])
cmd=[sys.executable,str(here/'single_gr.py'),str(here/'engine'),str(seed),str(args.output),
     '--n',str(v['n']),'--dx',str(v['dx']),'--G',str(v['G']),'--kick',str(v['kick']),
     '--levels',*map(str,v['levels']),'--end',str(v['end']),'--cadence',str(v['cadence']),
     '--scan',str(v['scan']),'--save-every',str(v['save_every']),'--radii',*map(str,v['radii'])]
if v['mask']:
    cmd.extend(['--mask',str(v['mask']),'--mask-from',str(v['mask_from'])])
if v['follow_horizon']:
    cmd.append('--follow-horizon')
if v.get('sky'):
    cmd.extend(['--sky',*map(str,v['sky'])])
env=os.environ.copy()
env.pop('OSCILLON_LAPSE_FORM',None)
env['OSCILLON_GEODESIC']='1' if v['geodesic'] else '0'
subprocess.run(cmd,env=env,check=True)
