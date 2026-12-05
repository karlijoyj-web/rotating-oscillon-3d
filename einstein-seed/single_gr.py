"""Test the spinning w_A145 seed using the independent Einstein-scalar engine."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import numpy as np

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("engine","seed","out"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--n",type=int,default=81)
    ap.add_argument("--dx",type=float,default=1.25)
    ap.add_argument("--levels",nargs="*",type=int,default=[65])
    ap.add_argument("--G",type=float,default=.000085)
    ap.add_argument("--kick",type=float,default=-.15)
    ap.add_argument("--end",type=int,default=120)
    ap.add_argument("--cadence",type=float,default=.5)
    ap.add_argument("--scan",type=float,default=2)
    ap.add_argument("--follow-horizon",action="store_true")
    ap.add_argument("--save-every",type=float,default=2)
    ap.add_argument("--mask",type=float,default=0)
    ap.add_argument("--mask-from",type=float,default=14)
    ap.add_argument("--radii",nargs="+",type=float,
                    help="Polar wave probes. Wide domains also sample 36, 48 and 60.")
    ap.add_argument("--sky",nargs="+",type=float,help="Measure transverse electric and magnetic curvature on these outer-grid spheres.")
    args=ap.parse_args()
    sys.path.insert(0,str(args.engine.resolve()))
    import initial, hierarchy
    from surfaces import spheres, lapse
    from constraints import check
    from wave_curvature import polar_curvature
    nodes,profile,velocity=np.loadtxt(args.seed).T
    def seed(axis,side):
        x,y,z=axis if isinstance(axis,tuple) else (axis,axis,axis)
        z,y,x=np.meshgrid(z,y,x,indexing="ij",sparse=True)
        r=np.sqrt(x*x+y*y+z*z)
        def radial(v):
            f=np.interp(r,nodes,v,right=0)
            f=np.where(r<nodes[0],v[0]+(r-nodes[0])*(v[1]-v[0])/(nodes[1]-nodes[0]),f)
            return np.where(r<nodes[-1],f,0)
        w=np.exp(-r*r/25)/16
        return radial(profile)+abs(args.kick)*w*(x*x-y*y),radial(velocity)-args.kick*.55*w*2*x*y
    initial.seed_fields=hierarchy.seed_fields=seed
    out=args.out
    out.mkdir(exist_ok=False,parents=True)
    wave_radii=args.radii or ([12,18,24,36,48,60] if (args.n//2)*args.dx>=70 else [12,18,24])
    settings=dict(n=args.n,dx=args.dx,levels=args.levels,G=args.G,kick=args.kick,end=args.end,
                  engine=args.engine.name,cadence=args.cadence,scan=args.scan,
                  mask=args.mask,mask_from=args.mask_from if args.mask else None,
                  seed_sha256=hashlib.sha256(args.seed.read_bytes()).hexdigest(),
                  follow_horizon=args.follow_horizon,save_every=args.save_every,
                  geodesic=os.environ.get('OSCILLON_GEODESIC')=='1',radii=wave_radii)
    if args.sky:
        settings['sky']=args.sky
    try:
        H=hierarchy.Hierarchy(args.n,args.dx,args.G,"pair",args.levels)
    except ArithmeticError as exc:
        (out/'launch.json').write_text(json.dumps(dict(**settings,error=str(exc)),indent=2))
        print(exc,flush=True)
        return
    (out/'launch.json').write_text(json.dumps(dict(**settings,initial=H.initial),indent=2))
    sky=None
    if args.sky:
        from sky_curvature import Sky
        sky=Sky(H,args.sky)
    dt=1/round(1/(args.dx*.095))
    h=H.spec[-1][1]
    radii=np.unique(np.r_[np.arange(max(.4,1.5*h),3,.2),np.arange(3,9,.35),np.arange(9,21,.75)])
    with (out/'geometry.csv').open('x') as geom,(out/'waves.csv').open('x') as waves:
        gw=csv.writer(geom,lineterminator='\n');ww=csv.writer(waves,lineterminator='\n')
        gw.writerow(['t','min_lapse','min_r_max_expansion_half','radius','max_out','max_in','trapped_spheres','H_RMS','H_relative','M_RMS','phi_center'])
        ww.writerow(['t','r','electric_plus','electric_cross'])
        steps=round(args.end/args.cadence)
        first_trapped=None
        for k in range(steps+1):
            t=k*args.cadence
            if sky is not None:
                sky.extract(H,args.G)
            for radius,plus,cross in polar_curvature(H,args.G,wave_radii):
                ww.writerow([t,radius,plus,cross])
            if args.mask and abs(t-args.mask_from)<1e-9:
                import ctypes
                H.dll.setInnerMask(ctypes.c_float(args.mask))
            masked=bool(args.mask and t>=args.mask_from)
            if k%max(1,round(args.scan/args.cadence))==0 and not masked:
                sc=spheres(H,h,np.zeros(3),radii,nt=8,naz=16)
                val=np.maximum(sc[:,2],sc[:,4])*sc[:,0]/2
                i=np.argmin(val); trapped=np.sum((sc[:,2]<0)&(sc[:,4]<0))
                s=H.state(len(H.spec)-1)
                center=s.shape[-1]//2
                errors=check(s,h,args.G)
                row=[t,float(np.min(lapse(s[17,3:-3,3:-3,3:-3]))),val[i],sc[i,0],sc[i,2],sc[i,4],trapped,*errors,float(s[18,center,center,center])]
                gw.writerow(row);geom.flush();waves.flush()
                if trapped:
                    if first_trapped is None or abs((t-first_trapped)/args.save_every-round((t-first_trapped)/args.save_every))<1e-8:
                        np.savez_compressed(out/f'trapped-{t:g}.npz', expansions=sc,state=s,h=h)
                    if first_trapped is None:first_trapped=t
                    if not args.follow_horizon:return
                if not np.isfinite(row).all():
                    raise ArithmeticError("nonfinite geometry")
            if k<steps:
                count=max(1,round(args.cadence/dt))
                H.advance(args.cadence/count,count)
    if sky is not None:
        sky.save(out/'sky.npz',args.cadence)
if __name__=="__main__":main()
