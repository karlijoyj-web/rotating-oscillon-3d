"""Check both mirror inputs, frequency contrast, drive width and time dependence."""
import csv
import math
from pathlib import Path
import sys

filename = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("paired.csv")
with filename.open() as f:
    rows = list(csv.DictReader(f))
assert len(rows) == 14
data = {(r["grid"],float(r["frequency"]),int(r["window_end"]),int(r["m"])):r for r in rows}
assert len(data) == 14
for (grid,omega,end,m),row in data.items():
    twin = data[grid,omega,end,-m]
    for key in ("exact_fit","original_fit","vacuum_S","driven_S"):
        assert math.isclose(float(row[key]),float(twin[key]),abs_tol=5e-7)
    for key in ("flux","L_vacuum","L_driven"):
        assert abs(float(row[key])+float(twin[key])) < 1e-5
    assert abs(float(row["vacuum_S"])-1) < 1e-5


def value(grid,omega,end,column="exact_fit"):
    return float(data[grid,omega,end,-2][column])


assert 1.37 < value("base",1.547,1200) < 1.39
assert abs(value("base",1.965,1200)-1) < 0.001
assert value("base",1.547,2400) < 0.93
assert abs(value("base",1.547,4800)-1) < 0.003
assert abs(value("fine_equal_source",1.547,1200,"L_driven")-
           value("base",1.547,1200,"L_driven")) < 0.1
print("14 rows checked: mirror amplitudes and signed observables, time windows and source width.")
