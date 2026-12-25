"""Static isolated WinLibs build. No output outside sim_spr."""
from pathlib import Path
import os,sys,tempfile
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path.insert(0,str(ROOT))
from ASTER_PS import build
build.OUT=HERE/'native'

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--compiler-bin',type=Path,default=build.WINLIBS)
    compiler_bin=p.parse_args().compiler_bin.resolve()
    build.OUT.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=build.OUT) as tmp:
        temp=Path(tmp)
        os.environ.update(TMP=str(temp),TEMP=str(temp))
        tools=build.preflight(compiler_bin,temp)
        build.build('restart',HERE/'restart.cpp',temp,tools,False)
        print(build.checked_exe('restart'))
