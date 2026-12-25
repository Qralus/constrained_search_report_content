"""Optimize over all binary refinements of the unique region of conflicting edges."""
from data import *
import time,sys
from functools import lru_cache

def units(k):
    tree=parse(original(k).read_text())
    edges=splits(tree)
    bad=conflicts(edges,group(k))
    inside={u for x in bad for u in edges[x]}
    assert len(inside)==len(bad)+1, 'This solver expects one connected region.'
    blocks=sorted([(sorted(leaves(tree,v,u)),subtree(tree,v,u)) for u in inside for v in tree[u]-inside])
    assert len(blocks)==len(bad)+3
    assert sorted(t for block,nw in blocks for t in block)==NAMES
    return blocks,bad
def block_ids(blocks):
    order={t:j for j,(block,_) in enumerate(blocks) for t in block}
    return np.array([order[t] for t in NAMES],np.int32)
def allowed(k,blocks):
    n=len(blocks)
    allm=(1<<n)-1
    labels=np.arange(allm+1,dtype=np.int32)
    accept=np.ones(allm+1,bool)
    for a,b in group(k):
        def carrying(side):
            return sum(1<<j for j,(s,_) in enumerate(blocks) if side.intersection(s))
        x,y=carrying(a),carrying(b)
        accept&=~(((labels&x)!=0)&((labels&x)!=x)&((labels&y)!=0)&((labels&y)!=y))
    accept[0]=accept[-1]=False
    assert np.all(accept==accept[::-1]) and accept[1<<np.arange(n)].all()
    return labels[accept]
def prepare(k,blocks,votes):
    # Sum gene support over quartets with one taxon from each of four distinct blocks.
    n=len(blocks)
    quartet=block_ids(blocks)[Q]
    relevant=np.all(np.diff(np.sort(quartet,axis=1),axis=1)!=0,axis=1)
    pp=np.array(list(combinations(range(n),2)))
    ids=np.full((n,n),-1,np.int32)
    a,b=pp.T
    ids[a,b]=ids[b,a]=np.arange(len(pp))
    scores=np.zeros((len(pp),len(pp)),np.int64)
    taxa=quartet[relevant]
    for i,(p,q,r,s) in enumerate(OPTIONS):
        np.add.at(scores,(ids[taxa[:,p],taxa[:,q]],ids[taxa[:,r],taxa[:,s]]),votes[relevant,i])
    scores=scores+scores.T
    assert scores.sum()==int(relevant.sum())*4000
    base=pairings(parse(original(k).read_text()))
    fixed=fullscore(votes[~relevant],base[~relevant])
    return relevant,fixed,pp,scores
def patterndata(blocks,valid,pp,matrix):
    # H(X,Y) = number of supported pairings ij|kl with ij in X and kl in Y;
    # scored only for disjoint X,Y. Coefficients and products are exact integers.
    n=len(blocks)
    H=(1<<n)-1
    idx=np.full(H+1,-1,np.int32)
    idx[valid]=np.arange(valid.size)
    pm=(1<<pp[:,0]) | (1<<pp[:,1])
    membership=((valid[:,None]&pm)==pm).astype(np.int8)
    lens=np.fromiter((int(m).bit_count() for m in valid),np.int32,count=len(valid))
    # Compute integer linear combinations using exact binary64 (all sums < 2^53).
    weights=membership.astype(np.float64)@matrix.astype(np.float64)
    assert weights.max()<=DEN and np.all(weights==np.rint(weights))
    weights=weights.astype(np.int32)
    selfcut=np.einsum('ij,ij->i',weights,membership[::-1,:],dtype=np.int64)
    assert (H^valid==valid[::-1]).all()
    return idx,lens,membership,weights,selfcut

def submasks(bits):
    groups=[np.zeros(1,np.int32)]
    for b in range(bits):
        groups.extend([np.concatenate((x,x|(1<<b))) for x in groups])
    return groups
def solve(k,alt=False):
    t0=time.perf_counter()
    d=D/k
    blocks,bad=units(k)
    votes=np.load(D/'votes.npy')
    n=len(blocks)
    H=(1<<n)-1
    relevant,fixed,pp,matrix=prepare(k,blocks,votes)
    valid=allowed(k,blocks)
    idx,lens,mem,weights,selfcut=patterndata(blocks,valid,pp,matrix)
    costs=[int((1<<(lens[(valid&(1<<i))==0]-1)).sum()) for i in range(n)]
    anchor=min(range(n),key=lambda i:(costs[i],-i if alt else i))
    target=H^(1<<anchor)
    top=int(idx[target])
    parents=np.flatnonzero((valid&(1<<anchor))==0)
    assert len(parents)*2==len(valid)
    half=(n+1)//2
    sub=submasks(half)
    def h(x,y):
        return np.einsum('ij,ij->i',weights[x],mem[y],dtype=np.int64)
    def tri(a,b,c):
        # When A is doubled and B,C have one leaf each, count
        # H(A,B+C)-H(A,B)-H(A,C). Rotate A,B,C to count all three cases.
        t=selfcut[a]+selfcut[b]+selfcut[c]
        return t-2*(h(a,b)+h(b,c)+h(c,a))
    best=np.full(valid.size,-10**13,np.int64)
    left=np.full(valid.size,-1,np.int32)
    ways=[0]*valid.size
    optways=[0]*valid.size
    for i in parents[lens[parents]==1]:
        best[i]=0;ways[i]=optways[i]=1
    samples=0;possible=0
    log=[]
    print(k,'blocks',n,'anchor',anchor,'clusters',len(parents),'constant F',fixed,flush=True)
    # For each cluster, enumerate once each partition into two nonempty daughters.
    # Ignore any split failing a group, or whose daughters have no legal refinements.
    for degree in range(2,n):
        ps=parents[lens[parents]==degree]
        uu=[];vv=[];ppar=[];local=0
        for i in ps:
            p=int(valid[i])
            small=p^(p&-p)
            lo=sub[small&((1<<half)-1)]
            hi=sub[small>>half]
            x=((hi[:,None]<<half)|lo).ravel()[1:]
            y=p^x
            a,b=idx[x],idx[y]
            ok=(a>=0)&(b>=0)
            if not ok.any():continue
            a=a[ok];b=b[ok]
            ok=(best[a]>=0)&(best[b]>=0)
            if not ok.any():continue
            a=a[ok];b=b[ok]
            uu.append(a);vv.append(b);ppar.append(i);local+=len(a)
        if not ppar:continue
        samples+=local
        u=np.concatenate(uu);v=np.concatenate(vv)
        sizes=np.array([len(a) for a in uu])
        start=np.cumsum(sizes)-sizes
        parent_ids=np.array(ppar,np.int32)
        o=np.repeat(len(valid)-1-parent_ids,sizes)
        values=best[u]+best[v]
        for j in range(0,len(u),4096):
            sl=slice(j,j+4096)
            gain=tri(u[sl],v[sl],o[sl])
            assert gain.min()>=0
            values[sl]+=gain
        best[parent_ids]=np.maximum.reduceat(values,start)
        win=values==np.repeat(best[parent_ids],sizes)
        first=np.minimum.reduceat(np.where(win,np.arange(local),local),start)
        left[parent_ids]=u[first]
        for i,a,b,j in zip(ppar,uu,vv,start):
            ways[i]=sum(ways[x]*ways[y] for x,y in zip(a.tolist(),b.tolist()))
            hits=win[j:j+len(a)]
            optways[i]=sum(optways[x]*optways[y] for x,y in zip(a[hits].tolist(),b[hits].tolist()))
        possible+=len(ppar)
        log.append(dict(block_count=degree,legal_clusters=len(ps),reachable_clusters=len(ppar),transitions=int(local)))
    assert best[top]>0 and best[top]%2==0
    trace=[]
    def emit(i):
        assert best[i]>=0
        if lens[i]==1:
            return blocks[int(valid[i]).bit_length()-1][1]
        x=int(left[i]);y=int(idx[valid[i]^valid[x]])
        z=idx[H^valid[i]]
        assert int(best[i]-best[x]-best[y])==int(tri(np.array([x]),np.array([y]),np.array([z]))[0])
        trace.append(dict(mask=hex(int(valid[i])),left=hex(int(valid[x])),right=hex(int(valid[y])),outside=hex(int(valid[z])),vertex_score=int(best[i]-best[x]-best[y]),subtree_score=int(best[i])))
        return '('+emit(x)+','+emit(y)+')'
    nw='('+blocks[anchor][1]+','+emit(top)[1:-1]+');'
    assert len(trace)==n-2 and sum(t['vertex_score'] for t in trace)==best[top]
    g=parse(nw)
    edges=splits(g)
    E0=splits(parse(original(k).read_text()))
    assert all(witnesses(edges,group(k))) and not conflicts(edges,group(k))
    assert E0.keys()-edges.keys()==bad
    actual=pairings(g)
    assert np.array_equal(actual[~relevant],pairings(parse(original(k).read_text()))[~relevant])
    ans=fullscore(votes,actual)
    assert ans==fixed+int(best[top])//2
    meta=dict(case=k,n_blocks=n,required_replacements=len(bad),retained=len(E0)-len(bad),
        anchor_block=anchor,allowed_oriented_clusters=len(parents),reachable_clusters=possible+n-1,
        transitions=int(samples),feasible_trees=ways[top],optimal_trees=optways[top],
        variable_quartets=int(relevant.sum()),constant_F=fixed,DP_doubled=int(best[top]),
        F=ans,Q_pct=100*ans/DEN,seconds=round(time.perf_counter()-t0,3))
    print(meta,flush=True)
    expected=json.loads((d/('alternative_anchor.json' if alt else 'dp.json')).read_text())
    assert all(meta[key]==value for key,value in expected.items() if key!='seconds')
    if not alt:
        assert nw==(d/'exact_best.nwk').read_text().strip()
        block_rows=[dict(id=i,leaf_count=len(s),taxa=','.join(s),subtree=t) for i,(s,t) in enumerate(blocks)]
        for name,records in [('blocks.tsv',block_rows),('recursion.tsv',log),('optimal_path.tsv',trace)]:
            assert table(d/name)==[{key:str(value) for key,value in row.items()} for row in records], name
    else:
        old=json.loads((d/'dp.json').read_text())
        assert old['anchor_block']!=anchor
        assert all(meta[key]==old[key] for key in ('F','feasible_trees','optimal_trees','DP_doubled','constant_F'))
        if old['optimal_trees']==1:assert edges.keys()==splits(parse((d/'exact_best.nwk').read_text())).keys()
    print('Archived optimum verified using anchor',anchor)
if __name__=='__main__':
    for k in ('58',):
        solve(k,'--check-anchor' in sys.argv)

