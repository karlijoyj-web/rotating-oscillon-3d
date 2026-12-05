"""Check horizon, parity, grid and null diagnostics from the released measurements."""
import csv
import hashlib
import json
from pathlib import Path
import numpy as np

base=Path(__file__).resolve().parent
result=base/'results'
read=lambda path:list(csv.DictReader(path.open()))
rows=read(result/'horizons.csv')
by_cut={(r['run'],float(r['t'])):r for r in rows}
def column(run,t,name):return float(by_cut[run,t][name])
def check_geometry(run,t):
    r=by_cut[run,t]
    assert int(r['bracketed'])==1 and float(r['inner_out_max'])<0<float(r['outer_out_min'])
    assert float(r['theta_in_max'])<0 and float(r['area_radius'])>0

for run,t in [('refined',21.5),('refined-fine',21.5),('refined',29.5),('refined-fine',29.5),
              ('deep',22),('deep-mirror',22),('refined-null',21.5)]:
    check_geometry(run,t)
for t in (21.5,29.5):
    a=column('refined',t,'a_star');b=column('refined-fine',t,'a_star')
    assert .00015<min(a,b)<max(a,b)<.0003
    assert abs(a-b)/abs(a)<.02
assert abs(column('deep',22,'a_star')+column('deep-mirror',22,'a_star'))<2e-7
assert abs(column('refined-null',21.5,'a_star'))<1e-7
fits=read(result/'intrinsic-witness.csv')
target=column('refined',21.5,'a_star')
assert len(fits)==3 and all(abs(float(f['a_star'])/target-1)<.01 for f in fits)
assert all(float(f['min_normalized_Zmu'])>0 and float(f['fitted_strain'])<float(f['initial_strain']) for f in fits)
radial=json.loads((result/'radial.json').read_text())
times=[r['crossing'] for r in radial]
assert abs(times[2]-times[1])<abs(times[1]-times[0]) and radial[-1]['mass_drift']<.0001
profiles=read(result/'profile-check.csv')
assert [int(v['matches_all_printed_columns']) for v in profiles]==[1,0]
for r in profiles:
    assert hashlib.sha256((base/r['profile']).read_bytes()).hexdigest()==r['sha256']
known={r['sha256'] for r in profiles}
for f in result.glob('*/launch.json'):
    assert json.loads(f.read_text())['seed_sha256'] in known
for row in rows:
    ok=float(row['inner_out_max'])<0<float(row['outer_out_min']) and float(row['theta_in_max'])<0
    assert int(row['bracketed'])==int(ok)
for name in ('headline-far','headline-wide'):
    for time in (14,134):
        check_geometry(name,time)
        assert 0 < column(name,time,'a_star') < .0003
    launch=json.loads((result/name/'launch.json').read_text())
    assert launch['seed_sha256']==profiles[0]['sha256'] and launch['G']==.0001

source={r['run']:r for r in read(result/'figure-source-power.csv') if r['early_end']=='1200'}
assert 110<float(source['extended-G100']['unnormalized_ratio'])<111
assert 35<float(source['extended-G100']['mean_square_ratio'])<37
assert 3.8<float(source['wide-G100']['mean_square_ratio'])<3.9
for r in source.values():
    assert np.isclose(float(r['late_mean_square'])/float(r['early_mean_square']),float(r['mean_square_ratio']))
far=[r for r in read(result/'far-wave.csv') if r['run']=='headline-far' and r['delay']=='monopole']
early=[r for r in far if r['u_start']=='0' and r['u_end']=='28']
assert len(early)==3 and all(float(r['correlation'])>.99 and r['within_flat_roundtrip']=='1' for r in early)
late=[r for r in far if r['u_start']=='28' and r['u_end']=='56' and r['within_flat_roundtrip']=='1']
assert len(late)==2 and all(1<float(r['relative_slow_band_energy'])<2 for r in late)
sky=read(result/'sky-energy.csv')
def measure(name,r,start,screen):
    return next(x for x in sky if x['run']==name and float(x['r'])==r and int(x['u0'])==start
                and x['screen']==screen and int(x['gauss_order'])==8)
for radius in (36,48):
    subtracted=measure('strong_minus_spherical',radius,28,'sphere')
    assert subtracted['within_flat_roundtrip']=='1' and 1.3<float(subtracted['late_over_early_slow'])<1.45
    assert float(subtracted['incoming_over_outgoing'])<.00002
    for start in (0,28):
        spherical=measure('sky-null',radius,start,'l2_m2')
        seeded=measure('sky-strong',radius,start,'l2_m2')
        assert float(spherical['slow_outgoing'])<2e-7*float(seeded['slow_outgoing'])
        modes=measure('strong_minus_spherical',radius,start,'l2_m2')
        full=measure('strong_minus_spherical',radius,start,'sphere')
        assert float(modes['slow_outgoing'])>.999*float(full['slow_outgoing'])
for row in read(result/'sky-comparison.csv'):
    assert row['original_geometry_prefix_equal']==row['original_polar_prefix_equal']=='1'
    assert float(row['axial_correlation'])>.99
print(f'{len(by_cut)} saved cuts. Trapping, spin sign, intrinsic fit, source powers, repeated geometry, wave direction and angular radiation controls checked.')
