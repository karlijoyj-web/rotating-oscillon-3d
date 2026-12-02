"""Run an independent deep merger or single-core preparation into a fresh CSV."""
import argparse
import csv
import ctypes as ct
import hashlib
import json
import os
from pathlib import Path
import platform
import struct
import subprocess
import tempfile
import time

import numpy as np

from diagnostics import DOUBLE, Probes

HERE = Path(__file__).resolve().parent
SEED_HASH = '574084e39ba30cacdc2f4ea0e875448f084de87f5af03637ae8f5bd13cd2d35f'


def compile_library(destination):
    mac = platform.system() == 'Darwin'
    cmd = [os.environ.get('CC','cc'), '-O3', '-fno-math-errno',
           *(['-dynamiclib'] if mac else ['-shared','-fPIC'])]
    opts = []
    if mac:
        for path in (Path('/opt/homebrew/opt/libomp'),Path('/usr/local/opt/libomp')):
            if (path/'lib/libomp.dylib').exists():
                opts = ['-Xpreprocessor','-fopenmp','-I'+str(path/'include'),
                        '-L'+str(path/'lib'),'-Wl,-rpath,'+str(path/'lib'),'-lomp']
                break
    else:
        opts = ['-fopenmp']
    src = [str(HERE/'advance.c'),str(HERE/'isotropic.c'),str(HERE/'observe.c'),'-lm','-o',str(destination)]
    if subprocess.run(cmd+opts+src).returncode:
        subprocess.run(cmd+src,check=True)


def launch(kind, n, width, probe, absorber):
    dx = width/n
    coord = (np.arange(n)+.5-n/2)*dx
    z,y,x = np.meshgrid(coord,coord,coord,indexing='ij',sparse=True)
    r = np.sqrt(x*x+y*y+z*z)
    if kind in ('matched','round'):
        nodes,f,p = np.loadtxt(HERE/'w_A145_seed.dat').T
        omega = .58445
    else:
        binary = (HERE/'mono_a10.bin').read_bytes()
        if hashlib.sha256(binary).hexdigest() != SEED_HASH:
            raise ValueError('Unexpected mono_a10 profile')
        count,dr,model,_,omega,_,_ = struct.unpack('<ididddd',binary[:48])
        assert model == 1
        nodes = np.arange(count)*dr
        f,p = np.frombuffer(binary[48:],'<f8').reshape(2,count)
    df = np.gradient(f,nodes)
    taper = lambda u: 1-3*u*u+2*u*u*u
    if kind == 'merger':
        field = np.zeros_like(r)
        velocity = np.zeros_like(r)
        for side in (-1,1):
            vx=-side*.22
            gamma=1/np.sqrt(1-vx*vx)
            xp=gamma*(x-side*11)
            rp=np.sqrt(xp*xp+(y-side*6)**2+z*z)
            fr=np.interp(rp,nodes,f)
            pr=np.interp(rp,nodes,p)
            grad=np.interp(rp,nodes,df)
            phase=-omega*vx*xp
            c,s=np.cos(phase),np.sin(phase)
            fade=taper(np.clip((rp-18)/4,0,1))
            field+=fade*(fr*c+pr*s/omega)
            velocity+=fade*gamma*(pr*c-omega*fr*s-vx*grad*xp*c/rp)
        eps=0.
    else:
        # The taper acts only on the remote tail of a single radial profile.
        fade=taper(np.clip((r-18)/4,0,1))
        base=fade*np.interp(r,nodes,f); vel=fade*np.interp(r,nodes,p)
        g=-fade*np.interp(r,nodes,df)/r
        qc,qs=g*(x*x-y*y),g*(2*x*y)*.80
        def spin_of(v):
            fz,fy,fx=np.gradient(v,dx)
            angle_grad=(x*fy-y*fx).ravel()[probe.index]
            return -np.dot(probe.cell[:,2],qs.ravel()[probe.index]*angle_grad)
        eps=0. if kind=='round' else np.sqrt(20/spin_of(qc))
        field,velocity=base+eps*qc,vel+eps*qs
    if absorber=='reference':
        damping=.4*np.clip((r-(width/2-6))/6,0,1)**3
    else:
        damping=.6*np.clip((r-(width/2-8))/8,0,1)**2
    return field,velocity,damping,eps


def evolve(o):
    n=o.n; width=o.width; dx=width/n; dt=1/o.steps
    if n%2 or o.steps%2 or dt/dx>1/np.sqrt(3): raise ValueError('Incompatible grid or time step')
    if width/2-8 <= 22: raise ValueError('Both shells must be inside the undamped region')
    output=o.output.resolve()
    if output.exists() or output.with_suffix('.json').exists(): raise FileExistsError(output)
    with tempfile.TemporaryDirectory() as tmp:
        binary=Path(tmp)/'solver.dylib'
        compile_library(binary); lib=ct.CDLL(str(binary))
        advance=lib.advance if o.operator=='seven' else lib.advance_isotropic
        advance.argtypes=[DOUBLE,DOUBLE,DOUBLE,ct.c_int,ct.c_int,ct.c_double,ct.c_double,ct.c_int]
        advance.restype=None
        probe=Probes(lib,n,width)
        field,velocity,damping,eps=launch(o.kind,n,width,probe,o.absorber)
        keep=(1-.5*dt*damping)/(1+.5*dt*damping)
        faces=sum(np.roll(field,1,i)+np.roll(field,-1,i)-2*field for i in range(3))
        lap=faces/dx**2
        if o.operator=='isotropic':
            edges=sum(np.roll(field,(u,v),(i,j))-field for i,j in ((0,1),(0,2),(1,2))
                      for u in (-1,1) for v in (-1,1))
            lap=(2*faces+edges)/(6*dx**2)
        previous=field-dt*velocity+.5*dt**2*(lap-field/np.sqrt(1+field*field)-damping*velocity)
        initial=probe.measure(field+.5*dt*velocity,field-.5*dt*velocity,dt)
        center=(n//2-1,n//2-1,n//2-1)
        initial['center']=field[center]
        config=dict(kind=o.kind,n=n,width=width,dx=dx,dt=dt,end=o.end,epsilon=float(eps),
                    initial_L15=float(initial['L15']),initial_E15=float(initial['E15']),threads=o.threads,
                    operator=o.operator,absorber=o.absorber)
        print(json.dumps(config),flush=True)
        for arr in (field,previous):
            arr[[0,-1],:,:]=0;arr[:,[0,-1],:]=0;arr[:,:,[0,-1]]=0
        del velocity,damping,lap
        with tempfile.TemporaryDirectory(dir=output.parent) as stage:
            csv_path=Path(stage)/'trace.csv'
            start=time.monotonic()
            with csv_path.open('x',newline='') as out:
                writer=csv.writer(out);writer.writerow(['t',*initial]);writer.writerow([0,*initial.values()])
                for end in range(1,o.end+1):
                    advance(field,previous,keep,n,o.steps,dx,dt,o.threads)
                    obs=probe.measure(field,previous,dt);obs['center']=.5*(field[center]+previous[center])
                    writer.writerow([end-.5*dt,*[format(v,'.12g') for v in obs.values()]])
                    if end%250==0 or end==o.end:
                        print(f'{end}/{o.end}  {time.monotonic()-start:.1f}s',flush=True)
            config['recorded_steps']=o.end
            cfg=Path(stage)/'meta.json';cfg.write_text(json.dumps(config,indent=2)+'\n')
            os.link(csv_path,output);os.link(cfg,output.with_suffix('.json'))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('kind',choices=('merger','single','matched','round'))
    cli.add_argument('output',type=Path)
    cli.add_argument('--n',type=int,default=128);cli.add_argument('--width',type=float,default=64.)
    cli.add_argument('--steps',type=int,default=10,help='Even updates per unit of time')
    cli.add_argument('--end',type=int,default=3500);cli.add_argument('--threads',type=int,default=7)
    cli.add_argument('--operator',choices=('seven','isotropic'),default='seven')
    cli.add_argument('--absorber',choices=('quadratic','reference'),default='quadratic')
    evolve(cli.parse_args())

