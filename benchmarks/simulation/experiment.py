"""Shared input, TSV and checked native-process helpers."""
from pathlib import Path
import csv, json, time, sys, subprocess, argparse
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STUDY = HERE.parent/'paper_20261220'
sys.path[:0]=[str(ROOT), str(STUDY/'audit')]
from ASTER_PS.build import checked_exe, clean_env, digest
import check as audit

def tsv(path,rows):
    rows=list(rows)
    with path.open('w',newline='',encoding='utf8') as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(f for row in rows for f in row)),delimiter='\t',lineterminator='\n')
        w.writeheader(); w.writerows(rows)

def inp(k):
    d=STUDY/'data'/k
    meta=json.loads((d/'manifest.json').read_text())
    f=d/'genetree.nw'
    assert digest(f)==meta['sha256'][f.name]
    return f

def group(k,a):
    return STUDY/'groups'/(k.split('_')[0]+'_'+a+'.tsv') if a!='free' else '-'

def native(args,wd,log):
    t=time.perf_counter()
    with (wd/log).open('wb') as h:
        p=subprocess.run(list(map(str,args)),cwd=wd,env=clean_env(),stderr=h,stdout=subprocess.PIPE)
    if p.returncode:
        raise RuntimeError((wd,p.returncode,(wd/log).read_text(errors='replace')[-1200:]))
    return p.stdout.decode(),time.perf_counter()-t

