"""Check the published numerical records or a separately regenerated results folder."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from background import PERIOD


def records(directory, name):
    with (directory/name).open() as file:
        return list(csv.DictReader(file))


def matching(rows, **params):
    def same(value, expected):
        return value == expected if isinstance(expected,str) else float(value) == expected
    return [row for row in rows if all(same(row[k],v) for k,v in params.items())]


def one(rows, **params):
    result=matching(rows,**params)
    assert len(result)==1, params
    return result[0]


def trace(rows, **change):
    params=dict(radius=40,spacing=0.125,harmonics=31,half_steps=256,sponge_width=8,
                launch="rotating",handedness=1,amplitude=1,frozen=0)
    selected=matching(rows,**(params|change))
    assert [int(v["beat"]) for v in selected]==list(range(161))
    names=("J15","flux15","point_flux15","q2_15","J22","flux22","point_flux22","q2_22")
    return np.array([[float(row[n]) for n in names] for row in selected])


def audit(folder):
    b=records(folder,"backgrounds.csv")
    m=records(folder,"multipliers.csv")
    p=records(folder,"outgoing-poles.csv")
    t=records(folder,"signed-traces.csv")
    c=json.loads((folder/"controls.json").read_text())
    release = c["spherical_boundary_release"]
    for boundary in ("absorbing", "reflecting"):
        assert [row["beat"] for row in release[boundary]] == [1,16,32,64,128,160]
    assert max(row["core_mismatch"] for row in release["reflecting"]) < 2e-6
    assert 0.05 < release["absorbing"][2]["core_mismatch"] < 0.06
    assert 0.81 < release["absorbing"][-1]["core_norm_ratio"] < 0.84
    assert (len(b),len(m),len(p),len(t))==(11,22,17,14*161)
    assert max(float(row["return_core"]) for row in b)<0.001
    fine=one(b,radius=40,spacing=0.0625,harmonics=47)
    assert float(fine["return_core"])<2e-9 and 0.069<float(fine["distance_to_seed"])<0.072
    assert max(c["direct_return_32_beats"])<3e-8
    assert all(0.19 < d < 0.25 for d in c["archived_seed"]["relative_changes"])
    assert c["vacuum_spectrum_error"]<1e-9
    assert abs(c["driven_matrix_gain"]-c["driven_scalar_gain"])<1e-6
    outgoing=c["outgoing_mode_current"]
    assert 0.015<outgoing["spin_change"]<0.017
    assert outgoing["integrated_outward_flux"]<0 and outgoing["fractional_closure"]<0.001
    for radius in (32,40,48):
        common=dict(radius=radius,spacing=0.125,harmonics=31,half_steps=256,spatial_order=4)
        open_mode=one(m,**common,sponge_width=8,sponge_strength=2)
        closed=one(m,**common,sponge_width=0)
        assert 1.007<float(open_mode["multiplier_per_beat"])<1.009
        assert 1.03<float(closed["multiplier_per_beat"])<1.05
        assert float(open_mode["mode_core_fraction"])>0.90
    pole=one(p,background_radius=40,background_spacing=0.125,match_radius=22,
             spacing=0.03125,sidebands_each_side=8,taper=4)
    assert 1.0079<float(pole["multiplier_per_beat"])<1.0081
    assert max(float(row["max_equation_residual"]) for row in p)<1e-7
    for radius in (32,40,48):
        y=trace(t,radius=radius)
        assert 10 < y[-1,0]/y[0,0] < 14
        for j in (0,4):
            delta=y[-1,j]-y[0,j]
            for offset in (1,2):
                assert abs(delta+y[-1,j+offset])<1e-5*abs(delta)
    main=trace(t)
    mirror=trace(t,handedness=-1)
    sign=np.array([-1,-1,-1,1]*2)
    np.testing.assert_allclose(mirror,main*sign,rtol=2e-12,atol=1e-13)
    np.testing.assert_allclose(trace(t,amplitude=0.5),main/4,rtol=2e-12,atol=1e-13)
    assert np.max(np.abs(trace(t,launch="standing")[:,[0,1,2,4,5,6]]))<1e-13
    frozen=trace(t,frozen=1)
    eigenmode=trace(t,launch="eigenmode")
    gain=(eigenmode[-1,0]/eigenmode[0,0])**(0.5/160)
    refined=one(m,radius=40,spacing=0.125,harmonics=31,half_steps=1024,sponge_width=8)
    assert abs(gain-float(refined["multiplier_per_beat"]))<3e-6
    assert 0.98 < frozen[-1,0]/frozen[0,0] < 1.0
    return {"period":PERIOD,"matrix_gain":float(refined["multiplier_per_beat"]),
            "outgoing_gain":float(pole["multiplier_per_beat"]),"direct_eigenmode_gain":gain,
            "spin_ratio_160":main[-1,0]/main[0,0],"frozen_ratio_160":frozen[-1,0]/frozen[0,0],
            "spin_gain_15":main[-1,0]-main[0,0],"outward_flux_15":main[-1,1],
            "spin_gain_22":main[-1,4]-main[0,4],"outward_flux_22":main[-1,5]}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",nargs="?",type=Path,default=Path(__file__).with_name("results"))
    print(json.dumps(audit(parser.parse_args().folder),indent=2))
