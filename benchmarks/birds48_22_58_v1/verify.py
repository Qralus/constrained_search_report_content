"""Score exact, unrooted splits and verify all quartet scores after all four timers stop."""
from run import *
from quartet_io import parse_newick
from collections import Counter
def graph(p):
    graph,leaves=parse_newick(read(p),str(p))
    g={i:set(vv) for i,vv in enumerate(graph)}
    if len(g[0])==2:
        a,b=g.pop(0)
        for u,v in [(a,b),(b,a)]:
            g[u].remove(0);g[u].add(v)
    m={v:k for k,v in leaves.items()}
    assert set(m.values())==set(taxa)
    assert Counter(map(len,g.values()))=={1:48,3:46} and len(g)==94
    return g,m
def component(g,m,v,p):
    if v in m:return bits[m[v]]
    return sum(component(g,m,c,v) for c in g[v]-{p})
def serialize(g,m,v,p=None):
    if v in m:return m[v]
    desc=[serialize(g,m,c,v) for c in g[v]-{p}]
    return '('+','.join(sorted(desc))+')'
def canonical(side):
    return min([side,full^side],key=lambda a:(a.bit_count(),tuple(names(a))))
def center(g,m):
    def key(v):
        sizes=[component(g,m,c,v) for c in g[v]]
        return (max(a.bit_count() for a in sizes),sum(a.bit_count()**2 for a in sizes),sorted(sizes))
    return min((v for v in g if v not in m),key=key)
def edge_sets(g,m):
    return {(u,v):canonical(component(g,m,v,u)) for u in g for v in g[u] if u<v and v not in m and u not in m}
def verify():
    # The packaged records are read-only inputs. Check all derived files in memory.
    def compare_text(p,v):
        assert read(p)==v, f'Newick mismatch in {p}'
    def compare_table(p,rows):
        with p.open(encoding='utf-8-sig',newline='') as f:
            saved=list(csv.DictReader(f,delimiter='\t'))
        assert saved==[{k:str(v) for k,v in r.items()} for r in rows], f'Results differ in {p}'

    assert dig(genes)==manifest['sha256']
    data=info(D/'selection.json')
    gg=data['groups']
    assert dig(ref_tree)==data['sha256']
    for k,g in gg.items():
        buf=csv.DictReader(read(D/(k+'.tsv')).splitlines(),delimiter='\t')
        assert g=={r['id']:[r['A'].split(','),r['B'].split(',')] for r in buf}
    assert all((D/'runs'/k/'completed.json').exists() for k in arms)
    from cross_score import directions,shared
    gs=[directions(line,bits) for line in read(genes).splitlines() if line.strip()]
    assert len(gs)==2000
    scored={}
    ref=as_splits(ref_tree)
    base=as_splits(D/'runs/original/tree.nw')
    assert len(base)==45
    basecanon={canonical(e) for e in base}
    rows=[];all_edges=[];witness=[];history=[];nwks=[]
    last=None
    for i,arm in enumerate(arms):
        folder=D/'runs'/arm
        inf=info(folder/'completed.json')
        if last:assert datetime.datetime.fromisoformat(inf['started'])>=last
        last=datetime.datetime.fromisoformat(inf['finished'])
        p=folder/'tree.nw'
        assert inf['tree_sha256']==dig(p) and inf['log_sha256']==dig(folder/'run.log')
        assert inf['input_sha256']==dig(genes)
        if arm in gg:assert inf['groups_sha256']==dig(D/(arm+'.tsv'))
        e=as_splits(p)
        g,m=graph(p)
        ce=set(edge_sets(g,m).values())
        assert len(e)==len(ce)==45 and ce=={canonical(x) for x in e}
        nwk=serialize(g,m,center(g,m))+';'
        newfile=folder/'unrooted.nwk'
        compare_text(newfile,nwk+'\n')
        assert as_splits(newfile)==e
        nwks.append(nwk)
        if e not in scored:
            verts=directions(nwk,bits)
            assert shared(verts,verts,48)==math.comb(48,4)
            scored[e]=sum(shared(verts,gene,48) for gene in gs)
        F=scored[e]
        log=read(folder/'run.log')
        if arm!='original':
            stages=list(csv.DictReader(read(folder/'stages.tsv').splitlines(),delimiter='\t'))
            assert int(stages[-1]['score'])==F and unrooted(stages[-1]['tree'],bits,'final')==e
            for x in stages:
                history.append({'panel':'ABCD'[i],'arm':arm,**x})
                if arm in gg and x['tree'].count(',')==47:
                    ne=unrooted(x['tree'],bits,x['stage'])
                    assert len(satisfied(ne,gg[arm]))==2
        else:
            assert F==int(re.findall(r'- Score: (\d+)',log)[-1])
        assert inf['shared_with_baseline']==len(base & e)
        nc=0
        for j,x in enumerate(sorted(ce,key=lambda x:(x.bit_count(),tuple(names(x)))),1):
            nc+=(x not in basecanon)
            all_edges.append(dict(panel='ABCD'[i],arm=arm,edge_id=f'E{j:02d}',color='green' if x not in basecanon else 'charcoal',side1=','.join(names(x)),side2=','.join(names(full^x))))
        assert nc==len(e-base)
        sat={}
        for k,gr in gg.items():
            sat[k]=satisfied(e,gr)
            for group,(a,b) in gr.items():
                witnesses=[x['edge_id'] for x in all_edges if x['arm']==arm and mask(x['side1'].split(','))&mask(a+b) in (mask(a),mask(b))]
                assert bool(witnesses)==(group in sat[k])
                witness.append(dict(arm=arm,grouping=k,group=group,required=int(k==arm),satisfied=int(bool(witnesses)),separating_edges=','.join(witnesses)))
        assert sat==inf['satisfied']
        if arm in gg:assert len(sat[arm])==2
        den=math.comb(48,4)*len(gs)
        r=dict(panel='ABCD'[i],arm=arm,algorithm='ASTER2' if i==0 else 'ASTER-PS',constraints=arm if arm in gg else 'none',dataset='sh_48_2000_v1',threads=8,
               F=F,Q_pct=round(100*F/den,8),denominator=den,seconds=round(inf['seconds'],5),batches=inf['batches'],rounds=inf['rounds'],splits=len(e),
               shared_original=len(e&base),different_from_original=nc,RF=len(e^base),shared_BT000001=len(e&ref),ref_hits=len(sat['ref']),random_hits=len(sat['random']),
               required=2 if arm in gg else 0,satisfied=len(sat[arm]) if arm in gg else '',unrooted_tree=f'runs/{arm}/unrooted.nwk')
        rows.append(r);print(r,flush=True)
    compare_table(D/'results.tsv',rows)
    compare_table(D/'splits.tsv',all_edges)
    compare_table(D/'witnesses.tsv',witness)
    compare_table(D/'aster_ps_stages.tsv',history)
    compare_text(D/'four_trees.nwk','\n'.join(nwks)+'\n')
    stats=info(D/'verified.json')
    assert rows==stats['summary'] and len(gs)==stats['gene_trees']
    assert len(scored)==stats['unique_topologies'] and dig(genes)==stats['source_sha256']
    print('All four runs and reference scores verified.')
if __name__=='__main__':verify()
