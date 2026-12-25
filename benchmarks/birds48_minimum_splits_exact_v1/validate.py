"""Independently score output trees with the project's vertex-intersection counter."""
from data import *
import sys
sys.path.insert(0,str(D.parent/'birds48_22_58_v1'))
from cross_score import directions,shared
from topology import unrooted

def verify():
    votes=np.load(D/'votes.npy',allow_pickle=False)
    bits={s:1<<i for i,s in enumerate(NAMES)}
    refgenes=[directions(t,bits) for t in SOURCE.read_text().splitlines() if t.strip()]
    assert len(refgenes)==2000
    results=[];memo={}
    for k in ('58',):
        d=D/k
        dp=json.loads((d/'dp.json').read_text())
        alt=json.loads((d/'alternative_anchor.json').read_text())
        assert dp['anchor_block']!=alt['anchor_block']
        assert all(dp[key]==alt[key] for key in ('F','feasible_trees','optimal_trees','DP_doubled','constant_F'))
        grp=group(k)
        A=parse(original(k).read_text());E=splits(A);bad=conflicts(E,grp)
        B=parse(result(k).read_text());F=splits(B);aster_ps_codes=pairings(B)
        base_codes=pairings(A)
        hist={r['arm']:r for r in table(prior(k)/'results.tsv')}
        af=int(hist['random']['F'])
        label='2+2 & '+k[0]+'+'+k[1]
        records=[]
        for kind,p in [('original',original(k)),('example',d/'example_min_splits.nwk'),('best',d/'exact_best.nwk'),('ASTER-PS',result(k))]:
            nw=p.read_text().strip()
            graph=parse(nw)
            edges=splits(graph)
            assert len(edges)==45
            feasible=sum(bool(v) for v in witnesses(edges,grp))
            assignments=pairings(graph)
            value=fullscore(votes,assignments)
            candidate=directions(nw,bits)
            key=frozenset(edges)
            if key not in memo:memo[key]=sum(shared(candidate,t,48) for t in refgenes)
            assert value==memo[key]
            q0=int((base_codes!=assignments).sum());qc=int((aster_ps_codes!=assignments).sum())
            assert len(Q)-qc==shared(candidate,directions(result(k).read_text(),bits),48)
            assert len(Q)-q0==shared(candidate,directions(original(k).read_text(),bits),48)
            baseline_lost=len(E.keys()-edges.keys());aster_ps_delta=len(F.keys()-edges.keys())
            mask=unrooted(nw,bits,str(p))
            assert len(mask)==45
            assert len(mask&unrooted(original(k).read_text(),bits,'original'))==45-baseline_lost
            assert len(mask&unrooted(result(k).read_text(),bits,'ASTER-PS'))==45-aster_ps_delta
            if kind=='original':assert value==int(hist['original']['F'])
            else:assert feasible==2 and not conflicts(edges,grp)
            if kind in ('example','best'):assert E.keys()-edges.keys()==bad
            if kind=='best':assert value==dp['F']
            if kind=='ASTER-PS':assert value==af
            if kind=='original':assert (d/'original.nwk').read_text().strip()==nw
            if kind=='ASTER-PS':assert (d/'ASTER-PS.nwk').read_text().strip()==nw
            r=dict(case=label,tree=kind,group_hits=feasible,replaced_original=baseline_lost,changed_quartets_original=q0,
                   F=value,Q_pct=round(value*100/DEN,9),aster_ps_minus_F=af-value,aster_ps_minus_Q_pp=round((af-value)*100/DEN,9),
                   shared_aster_ps_splits=45-aster_ps_delta,RF_to_aster_ps=2*aster_ps_delta,changed_quartets_aster_ps=qc,quartet_distance_to_aster_ps_pct=round(qc*100/len(Q),8),
                   independent_F=memo[key],sha256=hashlib.sha256(nw.encode()).hexdigest())
            print(k,kind,value,af-value,round((af-value)*100/DEN,6),45-aster_ps_delta,2*aster_ps_delta,qc,round(qc*100/len(Q),6),'vs baseline',q0,flush=True)
            records.append(r);results.append(r)
        assert (d/'random.tsv').read_bytes()==(prior(k)/'random.tsv').read_bytes()
        for r in records:assert r['F']==r['independent_F']
        assert records[1]['F']<=records[2]['F']
    assert table(D/'results.tsv')==[{key:str(val) for key,val in r.items()} for r in results]
    print('Verified all',len(results),'scores, constraints, split counts, distances, and tree hashes.')
if __name__=='__main__':verify()
