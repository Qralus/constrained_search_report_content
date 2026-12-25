"""Build original ASTER2 without changing its source or distributing its data files."""
from experiment import HERE, ROOT, json, digest
from ASTER_PS import build
from pathlib import Path
from tempfile import TemporaryDirectory

OUT=HERE/'baseline_static'

def original(compile_missing=False, compiler_bin=None):
    prev=build.HERE,build.OUT
    try:
        build.HERE=ROOT/'aster2'
        build.OUT=OUT
        meta=OUT/'astral.json'
        if not meta.exists() and compile_missing:
            OUT.mkdir(exist_ok=True)
            with TemporaryDirectory(dir=OUT) as tmp:
                stage=Path(tmp)
                tools=build.preflight(compiler_bin or build.WINLIBS,stage)
                build.build('astral',build.HERE/'src/driver.cpp',stage,tools,True)
        exe=build.checked_exe('astral')
        rec=json.loads(meta.read_text())
        candidate=json.loads((prev[1]/'astral.json').read_text())
        assert rec['compiler_sha256']==candidate['compiler_sha256']
        assert rec['flags'][:6]==candidate['flags'][:6] and rec['flags'][-1]==candidate['flags'][-1]=='-DASTRAL'
        assert all(digest(build.HERE/f)==sig for f,sig in rec['source_sha256'].items())
        assert all(digest(prev[0]/f)==sig for f,sig in candidate['source_sha256'].items())
        assert digest(build.HERE/'src/astral.hpp')==digest(prev[0]/'src/astral.hpp')
        return exe
    finally:
        build.HERE,build.OUT=prev
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--compiler-bin',type=Path,default=build.WINLIBS)
    print(original(True,p.parse_args().compiler_bin.resolve()))

