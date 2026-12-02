"""Print all study measurements, or verify the archived values against the traces."""
import argparse
import json
from pathlib import Path

import numpy as np

from extra import extra
from measure import ROOT, measure

def convert(value):
    if isinstance(value,np.ndarray):
        return value.tolist()
    if isinstance(value,np.generic):
        return value.item()
    raise TypeError(str(type(value)))

def compare(saved, fresh, path=''):
    if isinstance(saved,dict) and isinstance(fresh,dict):
        if saved.keys()!=fresh.keys(): raise ValueError('Different keys at '+path)
        for key in saved: compare(saved[key],fresh[key],path+'/'+key)
    elif isinstance(saved,list) and isinstance(fresh,list):
        if len(saved)!=len(fresh): raise ValueError('Different length at '+path)
        for i,(a,b) in enumerate(zip(saved,fresh)): compare(a,b,path+'/'+str(i))
    elif isinstance(saved,(int,float)) and isinstance(fresh,(int,float)):
        if not np.isclose(saved,fresh,rtol=5e-7,atol=1e-8):
            raise ValueError(f'{path}: recorded {saved}, recomputed {fresh}')
    elif saved!=fresh:
        raise ValueError('Different value at '+path)

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out',type=Path)
    cli.add_argument('--check',action='store_true')
    args=cli.parse_args()
    result=measure()
    result.update(extra())
    encoded=json.dumps(result,default=convert,allow_nan=False,indent=2)+'\n'
    if args.check:
        compare(json.loads((ROOT/'analysis'/'measurements.json').read_text()),json.loads(encoded))
        print('All recorded measurements matched the supplied traces.')
    if args.out:
        args.out.write_text(encoded)
    elif not args.check:
        print(encoded,end='')
