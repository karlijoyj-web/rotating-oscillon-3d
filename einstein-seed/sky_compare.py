"""Audit the repeat geometry and compare two independent axial electric-Weyl stencils."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from sky_score import read

root=Path(sys.argv[1])
writer=csv.writer(sys.stdout,lineterminator='\n')
writer.writerow('run reference radius original_geometry_prefix_equal original_polar_prefix_equal axial_correlation axial_relative_rms wave_samples'.split())
for name,reference in [('sky-strong','headline-far'),('sky-baseline','baseline-wide')]:
    folder=root/name
    if not (folder/'sky.npz').is_file():
        continue
    recorded=read(folder)
    launch=recorded['launch']
    prior=json.loads((root/reference/'launch.json').read_text())
    assert all(launch[k]==prior[k] for k in ['G','kick','n','dx','levels','seed_sha256','cadence'])
    def matches(file):
        return (root/reference/file).read_bytes().startswith((folder/file).read_bytes())
    original=np.genfromtxt(folder/'waves.csv',names=True,delimiter=',')
    for j,r in enumerate(recorded['r']):
        use=original['r']==r
        t=original['t'][use]
        np.testing.assert_array_equal(t,recorded['t'])
        field=recorded['fields'][:,j,-1,:2]
        polar=np.column_stack([original['electric_plus'][use],original['electric_cross'][use]])
        window=(t>=r)&(t<=r+56)
        a,b=field[window],polar[window]
        a-=a.mean(axis=0);b-=b.mean(axis=0)
        corr=np.sum(a*b)/(np.linalg.norm(a)*np.linalg.norm(b))
        residual=np.linalg.norm(a-b)/np.linalg.norm(b)
        writer.writerow([name,reference,r,int(matches('geometry.csv')),int(matches('waves.csv')),corr,residual,int(window.sum())])
