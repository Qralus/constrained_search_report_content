"""Replay frozen 8-tree and 9-tree pools in a fresh native process per arm."""
from experiment import HERE, audit, checked_exe, group, inp, native
from pathlib import Path
import argparse, tempfile


def replay(k,arm,exe):
    src = HERE/'runs'/k/arm
    ref = HERE/'frozen'/k/arm
    case = audit.Case(k)
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        args = [exe, inp(k), group(k,arm), src/'pool9']
        out, _ = native(args,Path(tmp),'replay.log')
    records = {tag:audit.read_tag(case,src,tag) for tag in audit.TAGS}
    scores = {}
    for line in out.splitlines():
        size,nw = line.split('\t')
        j = int(size)
        choices = [records[t][st] for t in audit.TAGS[:j] for st in audit.STAGES]
        weights = {tri:w for tree in choices for tri,w in tree.weights.items()}
        score = sum(weights[t] for _,t in audit.vertices(nw,case.bits))
        assert score==audit.optimum(weights,case.n)>=max(t.score for t in choices)
        edges = audit.unrooted(nw,case.bits,'replay')
        assert edges==audit.unrooted(audit.read(ref/f'dp{j}.nw'),case.bits,'archived DP')
        audit.metrics(case,arm,audit.Tree(nw,score,edges),None,'DP')
        scores[j]=score
    assert sorted(scores)==[8,9] and scores[8]<=scores[9]
    print('PASS',k,arm,scores,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dataset',choices=audit.KEYS,nargs='+',default=['s0200_ne1000000'])
    args=p.parse_args()
    exe=checked_exe('replay')
    for key in args.dataset:
        for a in audit.Case(key).arms:
            replay(key,a,exe)
