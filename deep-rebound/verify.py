"""Check the included data, scores and figure, with optional full reruns."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from score import HERE,compute


def compare_scores(measured, saved):
    if isinstance(saved,dict):
        assert measured.keys()==saved.keys()
        for key in saved: compare_scores(measured[key],saved[key])
    elif isinstance(saved,list):
        assert len(measured)==len(saved)
        for x,y in zip(measured,saved): compare_scores(x,y)
    elif isinstance(saved,float):
        np.testing.assert_allclose(measured,saved,rtol=2e-9,atol=2e-9)
    else:
        assert measured==saved


def verify(full=False,pixels=False):
    filelist=HERE/'MANIFEST.sha256'
    if filelist.exists():
        for line in filelist.read_text().splitlines():
            digest,name=line.split('  ',1)
            assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest,name
    for p in (HERE/'runs').glob('*.csv'):
        d=np.genfromtxt(p,delimiter=',',names=True)
        meta=json.loads(p.with_suffix('.json').read_text())
        assert len(d)==3501 and abs(d['t'][-1]-(3500-meta['dt']/2))<1e-8,p
        assert np.isfinite(d.view('<f8')).all(),p
    compare_scores(compute(HERE/'runs',HERE/'reference'),json.loads((HERE/'scores.json').read_text()))
    subprocess.run([sys.executable,'-B',str(HERE/'check_probes.py')],check=True)
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td)
        from PIL import Image
        for script,image in [('figure.py','rebound-and-lone-core.png'),('balance_figure.py','two-sphere-balance.png')]:
            subprocess.run([sys.executable,'-B',str(HERE/script),str(tmp/image)],check=True)
            expected=np.asarray(Image.open(HERE/image));actual=np.asarray(Image.open(tmp/image))
            assert expected.shape==actual.shape,image
            if pixels: assert np.array_equal(expected,actual),image
        if full:
            for name in ('standard','iso_ref72','matched'):
                original=HERE/'runs'/(name+'.csv')
                md=json.loads(original.with_suffix('.json').read_text());output=tmp/(name+'.csv')
                subprocess.run([sys.executable,'-B',str(HERE/'run.py'),md['kind'],str(output),
                                '--n',str(md['n']),'--width',str(md['width']),
                                '--steps',str(round(1/md['dt'])),'--threads',str(md['threads']),
                                '--operator',md.get('operator','seven'),'--absorber',md.get('absorber','quadratic')],
                               check=True,stdout=subprocess.DEVNULL)
                a=np.genfromtxt(original,delimiter=',',names=True);b=np.genfromtxt(output,delimiter=',',names=True)
                assert a.dtype.names==b.dtype.names and len(a)==len(b)
                for column in a.dtype.names:
                    np.testing.assert_allclose(a[column],b[column],rtol=2e-9,atol=2e-8,err_msg=name+'/'+column)
                print(name,'all recorded columns reproduced,',len(b),'rows; byte match',original.read_bytes()==output.read_bytes(),flush=True)
    print('Verified recorded scores, trace lengths, calibration, file hashes and both graphics.',flush=True)
    if pixels: print('Both figures also reproduced pixel for pixel.')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument('--full',action='store_true')
    cli.add_argument('--pixels',action='store_true',help='Require exact render on a matching font and Matplotlib setup.')
    args=cli.parse_args();verify(args.full,args.pixels)

