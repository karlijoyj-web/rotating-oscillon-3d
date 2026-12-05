"""Two-way 2:1 nested Cartesian grids, centered on the interaction region."""
import ctypes
import numpy as np
from scipy.ndimage import affine_transform, map_coordinates
from device import Evolution
from initial import initial,seed_fields
from surfaces import sample,slice_energy

class Hierarchy:
    def __init__(self,n,h,G,side,sizes):
        coarse,meta=initial(n,h,G,side)
        self.engine=Evolution(coarse)
        dll=self.engine.dll;self.dll=dll
        ptr=ctypes.POINTER(ctypes.c_float)
        dll.addLevel.argtypes=[ctypes.c_int]*5+[ptr];dll.addLevel.restype=ctypes.c_int
        dll.levelState.argtypes=[ctypes.c_int];dll.levelState.restype=ptr
        dll.advanceLevels.argtypes=[ctypes.c_float]*4+[ctypes.c_int];dll.advanceLevels.restype=ctypes.c_int
        self.spec=[];self.G=G
        center=np.zeros(3);np_prev=n
        parent=None
        for j,count in enumerate([n]+sizes):
            if count%2!=1:raise ValueError('odd number of points needed')
            dx=h/2**j
            if j:
                cy=0 if side=='pair' else (5.5 if side=='right' else -5.5)
                # Offset parent nodes to keep isolated waves on the fine grids.
                target=np.array([0.,cy,0.])
                if side!='pair' and j>=2: target[0]=(-3.6 if side=='left' else 3.6)
                offset=np.rint((target-center)/(2*dx)).astype(int)
                center=center+offset*(2*dx)
                parent_index=offset+np_prev//2
                if np.min(np.minimum(parent_index,np_prev-1-parent_index))-(count//2)*.5<4:
                    raise ValueError('refined grid extends outside parent')
                fresh=np.zeros((23,count,count,count),dtype=np.float32)
                c_offset=parent_index[::-1]-.5*(count//2)
                for k in [6,7,8,9,10,11,12]:
                    fresh[k]=affine_transform(parent[k],np.eye(3)*.5,offset=c_offset,
                                              output_shape=(count,)*3,order=3,mode='nearest')
                x=(np.arange(count)-count//2)*dx
                f,m=seed_fields(tuple(x+a for a in center),side)
                fresh[18]=f;fresh[19]=m*np.exp(-6*fresh[12])
            else:
                parent_index=[0]*3;fresh=coarse
            if dll.addLevel(j,count,*map(int,parent_index),fresh.ctypes.data_as(ptr)):
                raise MemoryError('failed to allocate refinement')
            self.spec.append((count,dx,center.copy()))
            np_prev=count;parent=fresh
        self.initial=meta
    def refine_center(self,count):
        n,dx,c=self.spec[-1]
        if (count//2)/2>=n//2-4:raise ValueError('fine grid does not fit')
        s=self.state(len(self.spec)-1);fine=np.empty((23,count,count,count),dtype=np.float32)
        offset=np.repeat(n//2-.5*(count//2),3)
        for k in range(23):
            fine[k]=affine_transform(s[k],np.eye(3)*.5,offset=offset,output_shape=(count,)*3,order=3,mode='nearest')
        ptr=ctypes.POINTER(ctypes.c_float)
        if self.dll.addLevel(len(self.spec),count,n//2,n//2,n//2,fine.ctypes.data_as(ptr)):
            raise MemoryError('late refinement allocation')
        self.spec.append((count,dx/2,c.copy()))
    def state(self,j):
        n=self.spec[j][0]
        return np.ctypeslib.as_array(self.dll.levelState(j),(23,n,n,n))
    def advance(self,dt,steps):
        if self.dll.advanceLevels(self.spec[0][1],dt,self.G,.065,steps):raise RuntimeError('GPU failure')
    def interp(self,xyz,indices=None):
        xyz=np.asarray(xyz)
        selected=np.zeros(len(xyz),dtype=int)
        for j,(n,dx,c) in enumerate(self.spec[1:],1):
            selected[np.max(np.abs(xyz-c),axis=1)<(n//2-4)*dx]=j
        chunks=[]
        for j,(n,dx,c) in enumerate(self.spec):
            mask=selected==j
            if mask.any(): chunks.append((mask,sample(self.state(j),xyz[mask]-c,dx,indices)))
        out=np.empty((len(xyz),chunks[0][1].shape[1]))
        for mask,a in chunks:out[mask]=a
        return out
    def energy(self,xy):
        xx,yy=np.meshgrid(xy,xy)
        image=np.zeros_like(xx)
        for j,(n,dx,c) in enumerate(self.spec):
            mask=(np.maximum(np.abs(xx-c[0]),np.abs(yy-c[1]))<(n//2-4)*dx)
            yyidx=(yy[mask]-c[1])/dx+n//2
            xxidx=(xx[mask]-c[0])/dx+n//2
            if mask.any():
                e=slice_energy(self.state(j),dx)
                image[mask]=map_coordinates(e,[yyidx,xxidx],order=1,mode='nearest')
        return image
