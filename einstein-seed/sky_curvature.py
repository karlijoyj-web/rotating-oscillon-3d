"""Extract the two transverse Weyl polarizations on finite coordinate spheres."""
from itertools import product
import numpy as np
from surfaces import physical, sym


def sky_grid():
    directions, meridian, azimuth, weights, orders = [], [], [], [], []
    for order in (4, 8):
        nodes, gauss = np.polynomial.legendre.leggauss(order)
        for mu, weight in zip(nodes, gauss):
            sine = np.sqrt(1 - mu*mu)
            for j in range(2*order):
                angle = 2*np.pi*j/(2*order)
                c, s = np.cos(angle), np.sin(angle)
                directions.append([sine*c, sine*s, mu])
                meridian.append([mu*c, mu*s, -sine])
                azimuth.append([-s, c, 0])
                weights.append(weight*np.pi/order)
                orders.append(order)
    # A separate axial probe uses the same x and y screen as the original fit.
    directions.append([0,0,1]); meridian.append([1,0,0]); azimuth.append([0,1,0])
    weights.append(0); orders.append(0)
    return tuple(map(np.asarray, (directions, meridian, azimuth, weights, orders)))


def curvature(get, spacing, gravity):
    """At native nodes compute metric, electric Weyl (up to trace) and magnetic Weyl."""
    axes = np.eye(3, dtype=int)
    zero = axes[0]*0
    def extrinsic(raw, metric):
        return np.exp(4*raw[:,12,None,None])*sym(raw[:,6:12])+metric*raw[:,13,None,None]/3
    raw = get(zero)
    metric = physical(raw)
    inverse = np.linalg.inv(metric)
    K = extrinsic(raw, metric)
    shape = (len(raw), 3, 3, 3)
    dg, dK = np.empty(shape), np.empty(shape)
    dd = np.empty((*shape,3))
    gradient = np.empty((len(raw),3))
    for i, ei in enumerate(axes):
        up, down = get(ei), get(-ei)
        gu, gd = physical(up), physical(down)
        dg[:,i] = (gu-gd)/(2*spacing)
        dK[:,i] = (extrinsic(up,gu)-extrinsic(down,gd))/(2*spacing)
        gradient[:,i] = (up[:,18]-down[:,18])/(2*spacing)
        dd[:,i,i] = (gu-2*metric+gd)/spacing**2
        for j, ej in enumerate(axes[:i]):
            dd[:,i,j] = dd[:,j,i] = (physical(get(ei+ej))-physical(get(ei-ej))
                                      -physical(get(-ei+ej))+physical(get(-ei-ej)))/(4*spacing**2)
    def first(d):
        return (d.transpose(0,2,1,3)+d.transpose(0,2,3,1)-d)/2
    conn = (inverse@first(dg).reshape(-1,3,9)).reshape(shape)
    derivative = np.stack([(inverse@(first(dd[:,i]).reshape(-1,3,9)-
                           dg[:,i]@conn.reshape(-1,3,9))).reshape(shape) for i in range(3)],axis=1)
    e = np.einsum
    ricci = (e('pkkij->pij',derivative)-e('pjkik->pij',derivative)
             +e('pkkl,plij->pij',conn,conn)-e('pkjl,plik->pij',conn,conn))
    electric = ricci+raw[:,13,None,None]*K-K@inverse@K-4*np.pi*gravity*e('pi,pj->pij',gradient,gradient)
    # The connection symmetric in the curl indices cancels identically.
    covariant = dK-e('pakj,pla->pklj',conn,K)
    curl = np.stack([covariant[:,1,2]-covariant[:,2,1],covariant[:,2,0]-covariant[:,0,2],
                     covariant[:,0,1]-covariant[:,1,0]],axis=1)
    magnetic = metric@curl/np.sqrt(np.linalg.det(metric))[:,None,None]
    return metric, electric, (magnetic+magnetic.transpose(0,2,1))/2


class Sky:
    def __init__(self, hierarchy, radii):
        self.radii=np.asarray(radii,dtype=float)
        self.n,self.h,center=hierarchy.spec[0]
        directions,tangent,azimuth,self.weights,self.orders=sky_grid()
        self.meridian=np.tile(tangent,(len(radii),1))
        self.azimuth=np.tile(azimuth,(len(radii),1))
        coordinates=(self.radii[:,None,None]*directions[None,:,:]-center).reshape(-1,3)/self.h+self.n//2
        base=np.floor(coordinates).astype(int)
        frac=coordinates-base
        offsets=np.array(list(product((0,1),repeat=3)))
        corners=(base[:,None,:]+offsets[None,:,:]).reshape(-1,3)
        self.nodes,self.reverse=np.unique(corners,return_inverse=True,axis=0)
        self.interpolation=np.prod(np.where(offsets[None,:,:],frac[:,None,:],1-frac[:,None,:]),axis=2)
        assert self.nodes.min()>=3 and self.nodes.max()<self.n-3
        self.records=[]

    def extract(self, hierarchy, gravity):
        state=hierarchy.state(0)
        def get(delta):
            x,y,z=(self.nodes+delta).T
            return state[:,z,y,x].T.astype(np.float64)
        def interpolate(a):
            corners=a[self.reverse].reshape(-1,8,3,3)
            return np.einsum('pc,pcij->pij',self.interpolation,corners)
        metric,electric,magnetic=map(interpolate,curvature(get,self.h,gravity))
        def dot(a,tensor,b):
            return np.einsum('pi,pij,pj->p',a,tensor,b)
        theta_len=np.sqrt(dot(self.meridian,metric,self.meridian))
        theta=self.meridian/theta_len[:,None]
        tangent=self.azimuth-theta*dot(theta,metric,self.azimuth)[:,None]
        phi_len=np.sqrt(dot(tangent,metric,tangent))
        phi=tangent/phi_len[:,None]
        row=[]
        for tensor in (electric,magnetic):
            row.extend([.5*(dot(theta,tensor,theta)-dot(phi,tensor,phi)),dot(theta,tensor,phi)])
        row.append(theta_len*phi_len)
        self.records.append(np.stack(row,axis=1).reshape(len(self.radii),len(self.orders),5))

    def save(self, path, cadence):
        np.savez_compressed(path,t=cadence*np.arange(len(self.records)),r=self.radii,
                            weights=self.weights,order=self.orders,fields=np.asarray(self.records))
