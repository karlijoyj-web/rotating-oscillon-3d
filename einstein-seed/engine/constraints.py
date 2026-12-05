"""Einstein constraints computed directly from the physical metric and K_ij.
Uses independent second-order differences at selected interior grid points.
"""
import numpy as np
from surfaces import sym,physical

def check(state,h,G,positions=None):
    n=state.shape[-1]
    limit=min(n//2-3,int(18/h))
    rng=np.random.default_rng(1204)
    # Same physical distribution across resolutions, with extra samples at
    # the center and along the entire approach corridor.
    points=np.vstack((rng.uniform(-1,1,(1500,3))*limit*h,
                      rng.normal(0,3.1,(2500,3))+rng.uniform(-1,1,(2500,1))*[11,5.5,0],
                      rng.normal(0,2,(1000,3))))
    if positions is not None:points=np.asarray(positions)
    ix=(np.clip(np.rint(points/h),-limit,limit).astype(int)+n//2).T
    cache={}
    def geometry(offset):
        key=tuple(offset)
        if key not in cache:
            x,y,z=ix+np.array(offset)[:,None]
            u=state[:,z,y,x].T.astype(np.float64)
            g=physical(u)
            Kij=np.exp(4*u[:,12,None,None])*sym(u[:,6:12])+g*u[:,13,None,None]/3
            gi=np.linalg.inv(g)
            cache[key]=(u,g,gi@Kij)
        return cache[key]
    u,g,B=geometry([0,0,0]);gi=np.linalg.inv(g)
    axes=np.eye(3,dtype=int)
    dg=[];dB=[];df=[];dK=[]
    dd=np.empty((len(u),3,3,3,3))
    for a,ea in enumerate(axes):
        up,gp,Bp=geometry(ea);um,gm,Bm=geometry(-ea)
        dg.append((gp-gm)/(2*h));dB.append((Bp-Bm)/(2*h))
        df.append((up[:,18]-um[:,18])/(2*h));dK.append((up[:,13]-um[:,13])/(2*h))
        dd[:,a,a]=(gp+gm-2*g)/h**2
        for b in range(a):
            eb=axes[b]
            dd[:,a,b]=dd[:,b,a]=(geometry(ea+eb)[1]-geometry(ea-eb)[1]-geometry(-ea+eb)[1]+geometry(-ea-eb)[1])/(4*h*h)
    dg=np.stack(dg,axis=1);dB=np.stack(dB,axis=1);df=np.stack(df,axis=1);dK=np.stack(dK,axis=1)
    def first_kind(d):
        return .5*(d.transpose(0,2,1,3)+d.transpose(0,2,3,1)-d)
    conn=gi@first_kind(dg).reshape(-1,3,9)
    conn=conn.reshape(-1,3,3,3)
    dconn=[]
    for a in range(3):
        change=first_kind(dd[:,a]).reshape(-1,3,9)-dg[:,a]@conn.reshape(-1,3,9)
        dconn.append((gi@change).reshape(-1,3,3,3))
    dconn=np.stack(dconn,axis=1)
    e=np.einsum
    ric=e('pkkij->pij',dconn)-e('pjkik->pij',dconn)+e('pkkl,plij->pij',conn,conn)-e('pkjl,plik->pij',conn,conn)
    curv=e('pij,pij->p',gi,ric)
    grad2=e('pi,pij,pj->p',df,gi,df)
    f=u[:,18];rho=.5*(u[:,19]**2+grad2)+f*f/(np.sqrt(1+f*f)+1)
    kterm=u[:,13]**2-e('pij,pji->p',B,B)
    matter=16*np.pi*G*rho
    H=curv+kterm-matter
    M=e('pjji->pi',dB)-dK+e('pjjl,pli->pi',conn,B)-e('plji,pjl->pi',conn,B)+8*np.pi*G*u[:,19,None]*df
    rms=lambda a:float(np.sqrt(np.mean(a*a)))
    return [rms(H),rms(H)/max(rms(curv)+rms(kterm)+rms(matter),1e-15),rms(M)]
