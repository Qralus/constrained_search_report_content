"""Rebuild one ordinary first-batch candidate and check the archived scores and topology."""
from pathlib import Path
from experiment import HERE, audit, checked_exe, inp, group, native
import argparse, tempfile


def one(k,arm,i):
    case=audit.Case(k)
    tag=f'T{i}'
    src=HERE/'runs'/k/arm
    original=audit.record(src/(tag+'.tsv'),21)
    cmd=[checked_exe('first8'),inp(k),group(k,arm),i,5000]
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        scratch=Path(tmp)
        result,_=native(cmd,scratch,tag+'.log')
    row=result.strip().split('\t')
    assert len(row)==21 and row[0]==tag and int(row[20])==case.m and row[12]==original[12]
    expected=audit.read_tag(case,src,tag)
    for j,step in enumerate(('raw','nni')):
        candidate=audit.candidate(case,row[8+j],int(row[6+j]),tuple(map(int,row[10+j].split())),tag)
        audit.metrics(case,arm,candidate,None,tag)
        assert expected[step].score==candidate.score and expected[step].edges==candidate.edges
    print('PASS',k,arm,tag,*row[6:8])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dataset',choices=audit.KEYS,default='s0200_ne1000000')
    p.add_argument('--arm',choices=['free','true','random'],default='free')
    p.add_argument('--index',type=int,choices=range(8),default=0)
    args=p.parse_args()
    one(args.dataset,args.arm,args.index)
