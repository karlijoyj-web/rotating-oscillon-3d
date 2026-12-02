"""Build and run the independent 3D solver for the supplied reference collision."""
import argparse
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    opt=cli.parse_args()
    output=opt.output.resolve()
    if output.exists() or not output.parent.is_dir():
        cli.error('choose a fresh file in an existing directory')
    mac=platform.system()=='Darwin'
    cc=os.environ.get('CC','cc')
    if mac:
        flags=['-dynamiclib']
        omp=next((d for d in (Path('/opt/homebrew/opt/libomp'),Path('/usr/local/opt/libomp'))
                  if (d/'lib'/'libomp.dylib').is_file()),None)
        if omp:
            flags+=['-Xpreprocessor','-fopenmp','-I'+str(omp/'include'),'-L'+str(omp/'lib'),
                    '-Wl,-rpath,'+str(omp/'lib'),'-lomp']
    else:
        flags=['-shared','-fPIC','-fopenmp']
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        lib=Path(tmp)/('advance.dylib' if mac else 'advance.so')
        build=[cc,'-O3','-fno-math-errno',*flags,str(HERE/'advance.c'),'-lm','-o',str(lib)]
        run=subprocess.run(build)
        if run.returncode:
            # The update also works serially on machines without an OpenMP runtime.
            serial=['-dynamiclib'] if mac else ['-shared','-fPIC']
            subprocess.run([cc,'-O3','-fno-math-errno',*serial,str(HERE/'advance.c'),'-lm','-o',str(lib)],check=True)
        stage=Path(tmp)/'trace.csv'
        subprocess.run([sys.executable,str(HERE/'replay.py'),str(HERE.parent/'seeds'/'mono_a8.bin'),
                        str(lib),str(stage)],check=True)
        os.link(stage,output)
    print(output)

if __name__=='__main__':
    main()
