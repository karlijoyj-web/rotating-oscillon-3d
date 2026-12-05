"""Validate exact frequency swaps, controls and the two-channel measurement."""
import csv,math,sys
from pathlib import Path
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('partners.csv')
rows=list(csv.DictReader(p.open()))
assert len(rows)==20
lookup={(r['grid'],float(r['drive']),float(r['partner']),int(r['m']),int(r['end'])):r for r in rows}
assert len(rows)==len(lookup)
def val(grid,w,v,m,end):
    return float(lookup[grid,w,v,m,end]['converted_action_flux'])
for r in rows:
    assert 0<=float(r['vacuum_action_flux'])<1e-12
    assert math.isfinite(float(r['converted_action_flux']))
for grid in ('base','wide','fine'):
    for v in (1.047,1.049):
        ab,ba=val(grid,1.547,v,-2,1200),val(grid,v,1.547,2,1200)
        assert min(ab,ba)>.2
        print(f'{grid} {v:.3f}: forward {ab:.6f} reverse {ba:.6f} symmetric difference {200*abs(ab-ba)/(ab+ba):.3f}%')
assert abs(val('base',1.547,1.049,-2,1200)-val('mirror',1.547,1.049,2,1200))<1e-7
assert val('off',1.547,1.965,-2,1200)<.001
assert val('base',1.547,1.049,-2,4800)<.002
