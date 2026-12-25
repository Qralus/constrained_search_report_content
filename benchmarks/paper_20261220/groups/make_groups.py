"""Sample four fixed isolation group sets, independently of the observed gene trees."""
from pathlib import Path
import csv, hashlib, json, sys, random
from collections import deque
ROOT=Path(__file__).resolve().parent
DATA=ROOT.parent/'data'
sys.path.insert(0,str(ROOT.parent/'audit'))
from tree_ops import parse_newick
SIZES=[(2,2),(2,3),(3,4),(4,4),(5,6)]
NES=(100000,300000,1000000)
def graph_for(n):
    trees=[(DATA/f's{n:04d}_ne{ne}'/'species_tree.nw').read_bytes() for ne in NES]
    assert len(set(trees))==1
    graph,leaf=parse_newick(trees[0].decode().strip(),'matched species tree')
    if len(graph[0])==2:
        l,r=graph[0]
        graph[0]=[]
        for v,w in ((l,r),(r,l)):
            graph[v].remove(0)
            graph[v].append(w)
    labels={idx:int(name) for name,idx in leaf.items()}
    assert set(labels.values())==set(range(1,n+1))
    return graph,labels,hashlib.sha256(trees[0]).hexdigest()
def distances(g,labels,u,v):
    queue=deque([(u,v,0)])
    d={}
    while queue:
        x,p,l=queue.popleft()
        if x in labels:d[labels[x]]=l
        for y in g[x]:
            if y!=p:queue.append((y,x,l+1))
    return d
def nearest(d,used,k,r):
    candidates=sorted(set(d)-used)
    r.shuffle(candidates)
    candidates.sort(key=d.get)
    return candidates[:k], [d[x] for x in candidates[:k]]
def make(n,mode):
    seed=2026122000+n+(mode=='random')
    r=random.Random(seed)
    g,names,digest=graph_for(n)
    used=set()
    events=[]
    rows=[]
    if mode=='true':
        edges=[(x,y,distances(g,names,x,y),distances(g,names,y,x))
               for x,neighbors in enumerate(g) if len(neighbors)==3
               for y in sorted(neighbors) if y>x and len(g[y])==3]
        assert len(edges)==n-3
    else:
        free=list(range(1,n+1)); r.shuffle(free)
    for i,(a,b) in enumerate(SIZES,1):
        event=dict(id=f'G{i}',size=[a,b])
        if mode=='true':
            choices=[(x,y,d,e) for x,y,d,e in edges if min(len(d),len(e))>=max(a,b)
                     and ((len(d.keys()-used)>=a and len(e.keys()-used)>=b)
                       or (len(d.keys()-used)>=b and len(e.keys()-used)>=a))]
            x,y,d,e=r.choice(choices)
            orient=[(p,q,f,h) for p,q,f,h in [(x,y,d,e),(y,x,e,d)]
                   if len(f.keys()-used)>=a and len(h.keys()-used)>=b]
            x,y,d,e=r.choice(orient)
            A,da=nearest(d,used,a,r);B,db=nearest(e,used,b,r)
            event.update(eligible_edges=len(choices),oriented_edge=[x,y],A_edge_side=sorted(d),side_sizes=[len(d),len(e)],
                         dist_to_A_endpoint=da,dist_to_B_endpoint=db)
        else:
            start=len(used)
            A=free[start:start+a];B=free[start+a:start+a+b]
            event.update(offset_zero_based=start)
        assert len(set(A+B))==a+b and not used.intersection(A+B)
        used.update(A+B)
        rows.append(dict(id=f'G{i}',A=','.join(map(str,A)),B=','.join(map(str,B))))
        events.append(dict(**event,A=A,B=B))
    assert len(used)==35
    name=f's{n:04d}_{mode}'
    with (ROOT/(name+'.tsv')).open(encoding='utf8',newline='') as stream:
        assert rows == list(csv.DictReader(stream,delimiter='\t'))
    event_record=dict(n=n,mode=mode,seed=seed,truth_sha256=digest,events=events)
    if mode=='random':event_record.update(shuffle=free)
    assert event_record==json.loads((ROOT/(name+'.json')).read_text(encoding='utf8'))
    print('PASS',name,'all five groups, random draws, and truth checksum')
if __name__=='__main__':
    for n in (200,1000):
        for mode in ('true','random'):make(n,mode)
