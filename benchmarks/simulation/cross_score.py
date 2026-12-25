"""Exact, backend-independent quartet count on the final complete binary trees.

For each matched quartet a b | c d, pick the internal vertex on the candidate
where a and b are together and c and d are on different arms. In the gene
tree pick the vertex where c and d are together and a and b are separate.
Each agreeing quartet has two choices of which pair to name a,b.
"""
from experiment import *
import numpy as np
import re
def directions(text,bits):
    text=re.sub(r':[^,();]+','',text)
    text=re.sub(r'\)[^(),;]+',')',text)
    full=(1<<len(bits))-1
    frames=[]; vertices=[]
    for t in re.findall(r'[(),;]|[^(),;\s]+',text):
        if t=='(':frames.append([])
        elif t==')':
            a=frames.pop()
            mask=sum(a)
            if frames:
                assert len(a)==2 and (a[0]&a[1])==0
                vertices.append((a[0],a[1],full^mask));frames[-1].append(mask)
            else:
                assert mask==full and len(a) in (2,3)
                if len(a)==3:vertices.append(tuple(a))
        elif t not in ',;':frames[-1].append(bits[t])
    assert len(vertices)==len(bits)-2
    return vertices

def shared(x,y,n):
    # One intersection table per pair of internal vertices. Four entries
    # determine all nine when row and column totals are known.
    h,w=len(x),len(y)
    f=np.array([[s[0].bit_count(),s[1].bit_count()] for s in x],dtype=np.int64)
    g=np.array([[t[0].bit_count(),t[1].bit_count()] for t in y],dtype=np.int64)
    a,b,d,e=np.fromiter((v for u,z,_ in x for p,q,_ in y for v in
        ((u&p).bit_count(),(u&q).bit_count(),(z&p).bit_count(),(z&q).bit_count())),
        dtype=np.int64,count=h*w*4).reshape(h,w,4).transpose(2,0,1)
    c=f[:,0,None]-a-b
    k=f[:,1,None]-d-e
    l=g[None,:,0]-a-d
    m=g[None,:,1]-b-e
    o=n-g[None,:,0]-g[None,:,1]-c-k
    t=(b*c*d*l+a*c*e*m+a*b*k*o+e*k*a*l+d*k*b*m+d*e*c*o+m*o*a*d+l*o*b*e+l*m*c*k)
    total=int(t.sum())
    assert total%2==0
    return total//2
def run(k):
    case=audit.Case(k)
    genes=[directions(t,case.bits) for t in inp(k).read_text().splitlines() if t.strip()]
    assert len(genes)==case.m
    def rows(rel):
        with (HERE/rel).open(encoding="utf-8-sig") as f:
            return list(csv.DictReader(f,delimiter="\t"))
    q=next(r for r in rows("inputs/table1_verified.tsv") if r["name"]==k)
    lab=[("species tree",STUDY/"data"/k/"species_tree.nw",int(q["F"]))]
    if "--truth-only" not in sys.argv:
        lab.extend((r["arm"],HERE/r["tree"],int(r["F"]))
                   for r in rows("serial5000/summary.tsv") if r["dataset"]==k)
        assert len(lab)==5
    counts={}
    for arm,path,F in lab:
        text=path.read_text(encoding="utf8").strip()
        key=audit.unrooted(text,case.bits,arm)
        if key not in counts:
            tree=directions(text,case.bits)
            counts[key]=sum(shared(tree,gene,case.n) for gene in genes)
        assert counts[key]==F,(arm,F,counts[key])
        print("PASS",k,arm,F,flush=True)

if __name__=="__main__":
    run("s0200_ne1000000")
