"""Exact unweighted quartet votes for the 2+2 and 5+8 experiment."""
from pathlib import Path
from itertools import combinations
from collections import Counter,defaultdict
import csv, hashlib, re, json
import numpy as np

D=Path(__file__).resolve().parent
ROOT=D.parents[1]
GENES=ROOT/'gene_trees'/'sh_48_2000_v1'
MAN=json.loads((GENES/'manifest.json').read_text(encoding='utf-8-sig'))
NAMES=sorted(MAN['taxa'])
N=len(NAMES)
IDX={name:t for t,name in enumerate(NAMES)}
Q=np.array(list(combinations(range(N),4)),dtype=np.int16)
OPTIONS=((0,1,2,3),(0,2,1,3),(0,3,1,2))
PAIRS=[(x,y) for a,b,c,d in OPTIONS for x,y in [(a,b),(c,d)]]
CI=np.array([Q[:,i]*N+Q[:,j] for i,j in PAIRS])
ALL=frozenset(NAMES)
SOURCE=GENES/'genetree.nw'
assert N==48 and len(Q)==194580 and MAN['n_gene_trees']==2000
assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==MAN['sha256']
DEN=len(Q)*MAN['n_gene_trees']
def table(p):
    with p.open(encoding='utf-8-sig',newline='') as t:
        return list(csv.DictReader(t,delimiter='\t'))
def write_table(path,rows,delim='\t'):
    with path.open('w',encoding='utf-8-sig' if delim==',' else 'utf8',newline='') as t:
        f=csv.DictWriter(t,fieldnames=list(rows[0]),delimiter=delim)
        f.writeheader()
        f.writerows(rows)
def json_out(path,obj):
    path.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def prior(k):return D.parent/('birds48_22_'+k+'_v1')
def original(k):return prior(k)/'runs/original/unrooted.nwk'
def result(k):return prior(k)/'runs/random/unrooted.nwk'
def group(k):
    return [(set(r['A'].split(',')),set(r['B'].split(','))) for r in table(prior(k)/'random.tsv')]
def parse(nw):
    g=defaultdict(set)
    stack=[]
    i=0
    for s in re.findall(r'[A-Z]{5}|[()]',nw):
        if s==')':stack.pop();continue
        x=i if s=='(' else s
        if stack:
            g[x].add(stack[-1])
            g[stack[-1]].add(x)
        if s=='(':
            stack.append(x)
            i+=1
    if len(g[0])==2:
        a,b=g.pop(0)
        for u,v in [(a,b),(b,a)]:
            g[u].remove(0)
            g[u].add(v)
    assert not stack and {x for x in g if type(x)==str}==ALL
    assert Counter(map(len,g.values()))=={1:48,3:46}
    return g
def subtree(g,u,v):
    if isinstance(u,str):return u
    return '('+','.join(sorted(subtree(g,w,u) for w in g[u] if w!=v))+')'
def leaves(g,u,v):
    if isinstance(u,str):return frozenset([u])
    return frozenset().union(*(leaves(g,w,u) for w in g[u] if w!=v))
def splits(g):
    return {min((leaves(g,u,v),leaves(g,v,u)),key=lambda s:(len(s),sorted(s))):(u,v) for u in g if type(u)==int for v in g[u] if type(v)==int and u<v}
def conflicts(edges,groups):
    return {s for s in edges if any(a&s and a-s and b&s and b-s for a,b in groups)}
def witnesses(edges,groups):
    return [[s for s in edges if (a<=s and not b&s) or (b<=s and not a&s)] for a,b in groups]
def dist(g):
    root=next(iter(g))
    parent={root:None}
    path={root:0}
    order=[root]
    for x in order:
        for y in g[x]:
            if y==parent[x]:continue
            parent[y]=x
            path[y]=path[x]|(1<<len(order))
            order.append(y)
    p=[path[v] for v in NAMES]
    return np.fromiter(((a^b).bit_count() for a in p for b in p),np.uint8,N*N)
def pairings(g):
    d=dist(g)
    a,b,c,x,y,z=d[CI]
    sums=np.array([a+b,c+x,y+z])
    assert np.all((sums==sums.min(0)).sum(0)==1)
    return np.argmin(sums,axis=0)
def fullscore(votes,codes):
    return int(votes[np.arange(len(codes)),codes].sum(dtype=np.int64))
def count_genes():
    trees=[nw for nw in SOURCE.read_text().splitlines() if nw.strip()]
    assert len(trees)==2000
    ds=np.stack([dist(parse(nw)) for nw in trees],axis=1)
    votes=np.zeros((len(Q),3),np.int32)
    for start in range(0,len(Q),512):
        cols=slice(start,start+512)
        p,q,r,s,t,u=ds[CI[:,cols]]
        a=p+q;b=r+s;c=t+u
        votes[cols,0]=((a<b)&(b==c)).sum(1)
        votes[cols,1]=((b<c)&(c==a)).sum(1)
        votes[cols,2]=((c<a)&(a==b)).sum(1)
    assert (votes.sum(axis=1)==len(trees)).all()
    expected=np.load(D/'votes.npy',allow_pickle=False)
    assert np.array_equal(votes,expected)
    print('Verified all',len(Q),'quartet vote triples from',len(trees),'gene trees.')
    return votes
if __name__=='__main__':
    votes=count_genes()
    for k in ('58',):
        for path in (original(k),result(k),D/k/'example_min_splits.nwk'):
            tree=parse(path.read_text())
            print(k,path,fullscore(votes,pairings(tree)),[len(w) for w in witnesses(splits(tree),group(k))])
