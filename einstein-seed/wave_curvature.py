"""Electric Weyl curvature along the north pole in an orthonormal screen.

Use the Gauss equation, including the trace-free scalar stress. No wave-zone
or null-infinity interpretation is assumed. Physical metric and K convention
come from the same geometry module as the independent constraint monitor.
"""
import numpy as np
from surfaces import physical,sym

def polar_curvature(H,G,radii=(12,18,24)):
    # Use only native grid points; use one stencil wholly on the given level.
    values=[]
    for target in radii:
        candidates=[j for j,(n,h,c) in enumerate(H.spec) if target/h+5<n//2]
        if not candidates:
            raise ValueError(f'No complete native stencil at radius {target}')
        j=candidates[-1];n,h,_=H.spec[j];s=H.state(j)
        radius=round(target/h)*h
        idx=np.array([n//2,n//2,n//2+round(radius/h)],dtype=int)
        def u(d):
            x,y,z=idx+d
            return s[:,z,y,x].astype(float)[None,:]
        def metric(d):return physical(u(d))[0]
        zero=np.zeros(3,dtype=int);axes=np.eye(3,dtype=int)
        v=u(zero);g=metric(zero);inv=np.linalg.inv(g)
        K=np.exp(4*v[0,12])*sym(v[:,6:12])[0]+g*v[0,13]/3
        def first(d):
            return .5*(d.transpose(1,0,2)+d.transpose(1,2,0)-d)
        def connection(d):
            dg=np.array([(metric(d+a)-metric(d-a))/(2*h) for a in axes])
            return (np.linalg.inv(metric(d))@first(dg).reshape(3,9)).reshape(3,3,3)
        gam=connection(zero)
        # Twice differentiating with centered first derivatives preserves a
        # consistent second-order finite difference at these smooth probes.
        dgam=np.array([(connection(a)-connection(-a))/(2*h) for a in axes])
        e=np.einsum
        Ric=e('kkij->ij',dgam)-e('jkik->ij',dgam)+e('kkl,lij->ij',gam,gam)-e('kjl,lik->ij',gam,gam)
        df=np.array([(u(a)[0,18]-u(-a)[0,18])/(2*h) for a in axes])
        E=Ric+v[0,13]*K-K@inv@K-4*np.pi*G*np.outer(df,df)
        ex=np.array([1.,0.,0.]);ey=np.array([0.,1.,0.])
        ex/=np.sqrt(ex@g@ex)
        ey-=ex*(ex@g@ey);ey/=np.sqrt(ey@g@ey)
        values.append((radius,.5*(ex@E@ex-ey@E@ey),ex@E@ey))
    return values
