"""Local Metal driver. State layout is (field,z,y,x)."""
import ctypes
from pathlib import Path
import tempfile
import hashlib
import subprocess
import numpy as np

HERE=Path(__file__).resolve().parent

class Evolution:
    def __init__(self,initial):
        n=initial.shape[-1]
        src=HERE/'compute.m'
        key=hashlib.sha256(src.read_bytes()).hexdigest()[:16]
        cache=Path(tempfile.gettempdir())/('oscillon-einstein-'+key)
        cache.mkdir(exist_ok=True)
        lib=cache/'compute.dylib'
        if not lib.exists():
            with tempfile.TemporaryDirectory(dir=cache) as d:
                temp=Path(d)/lib.name
                subprocess.run(['clang','-O2','-fobjc-arc','-dynamiclib',str(src),'-framework','Metal','-framework','Foundation','-o',str(temp)],check=True)
                temp.replace(lib)
        self.dll=ctypes.CDLL(str(lib))
        ptr=ctypes.POINTER(ctypes.c_float)
        self.dll.start.argtypes=[ctypes.c_char_p,ctypes.c_int,ptr]
        self.dll.start.restype=ptr
        self.dll.advance.argtypes=[ctypes.c_float]*4+[ctypes.c_int]
        self.dll.advance.restype=ctypes.c_int
        start=self.dll.start(bytes(HERE/'bssn.metal'),n,initial.ctypes.data_as(ptr))
        if not start: raise RuntimeError('Metal initialization failed')
        self.state=np.ctypeslib.as_array(start,initial.shape)
    def advance(self,h,dt,G,diss,steps):
        if self.dll.advance(h,dt,G,diss,steps): raise RuntimeError('GPU step failed')
