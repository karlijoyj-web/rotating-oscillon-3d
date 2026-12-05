"""Spherical horizon-penetrating control with the same matter profile on a flat initial slice."""
import argparse,json,sys
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('engine',type=Path);p.add_argument('seed',type=Path)
a=p.parse_args();sys.path.insert(0,str(a.engine.resolve()))
import collapse as pg
nodes,profile,vel=np.loadtxt(a.seed).T
def init(self,step,outer,gravity,radial):
    self.h=step;self.gravity=gravity;self.radial=radial;self.n=round(outer/step)
    self.faces=np.arange(self.n+1)*step;self.r=self.faces[:-1]+step/2
    self.volume=step*(self.r**2+step**2/12)
    self.state=np.stack([np.interp(self.r,nodes,x,right=0) for x in (profile,vel)])
pg.RadialSeed.__init__=init
rows=[]
for h,outer in [(.08,65),(.04,65),(.02,80)]:
    v=pg.evolve(h,outer,.000085,75,pg.load_metric())
    rows.append(dict(h=h,outer=outer,crossing=v['crossing'],maximum_initial=float(max(v['start'])),
                     maximum_final=float(max(v['finish'])),minimum_outgoing=float(min(v['outgoing'])),
                     mass_drift=v['relative_mass_drift'],balance=v['gate_balance_error']))
print(json.dumps(rows,indent=2))
