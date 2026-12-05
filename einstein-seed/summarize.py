"""Create portable run, horizon and polarization tables from the included receipts."""
from pathlib import Path
import csv,json
import numpy as np

root=Path(__file__).resolve().parent/'results'
def geometry():
    rows=[]
    for f in sorted(root.glob('*/geometry.csv')):
        d=np.genfromtxt(f,names=True,delimiter=',')
        d=np.atleast_1d(d)
        good=np.isfinite(d['min_lapse'])&np.isfinite(d['max_out'])
        hits=d[good&(d['trapped_spheres']>0)]
        v=json.loads(f.with_name('launch.json').read_text())
        rows.append([f.parent.name,v['G'],v['kick'],v['dx'],v['dx']/2**len(v['levels']),
                    len(d),d['t'][good][-1],d['t'][~good][0] if (~good).any() else None,
                    hits['t'][0] if len(hits) else None,v['initial']['ADM_mass_length']])
    return rows
def horizons():
    rows=[]
    for f in sorted(root.glob('*/*spin*.json')):
        z=json.loads(f.read_text());t=float(z['snapshot'].removeprefix('trapped-').removesuffix('.npz'))
        bracketed=(z['brackets']['0.9'][1]<0<z['brackets']['1.1'][0] and z['ingoing_max']<0)
        rows.append([f.parent.name,t,z['mode'],z['dx'],z['area_radius'],z['cut_spin'],z['a_star'],
                     z['area_preserving_a_star'],z['outward_min_max'][0],z['outward_min_max'][1],z['ingoing_max'],
                     z['brackets']['0.9'][1],z['brackets']['1.1'][0],*z['shell_constraint'],int(bracketed)])
    return rows
def save(name,cols,rows):
    with (root/name).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(cols.split());w.writerows(rows)
if __name__=='__main__':
    save('geometry-summary.csv','run G kick outer_dx finest_dx samples last_finite first_nonfinite first_trapped adm_mass_length',geometry())
    save('horizons.csv','run t interpolation dx area_radius J_geom a_star area_preserving_a_star theta_out_min theta_out_max theta_in_max inner_out_max outer_out_min H_abs H_rel M_abs bracketed',horizons())
