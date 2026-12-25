"""Read-only reproduction checks for Tables 3-5. Python 3.10+, standard library."""
from pathlib import Path
import csv
import json
import math
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'paper_20261220/audit'))
import check as audit

K = 's0200_ne1000000'


def rows(path):
    with (HERE / path).open(encoding='utf-8-sig', newline='') as h:
        return list(csv.DictReader(h, delimiter='\t'))


def insertion():
    published = {(r['dataset'], r['arm']): r for r in rows('insertion_only.tsv')}
    assert len(published) == 18
    totals = dict.fromkeys(['splits_added', 'hits_added', 'macro_added', 'macro_hits_added'], 0)
    for k in audit.KEYS:
        case = audit.Case(k)
        for arm in case.arms:
            folder = HERE/'runs'/k/arm
            # read_tag validates both trees in each record. Only 'raw' contributes here.
            candidates = {t: audit.read_tag(case, folder, t) for t in audit.TAGS}
            for tag, trees in candidates.items():
                audit.metrics(case, arm, trees['raw'], None, tag)
            record = next(r for r in audit.coverage(case, arm, candidates, {}) if r['stage']=='raw')
            ref = published[k, arm]
            for field, value in ref.items():
                if field.endswith('_5000'):
                    assert int(value) == record[field[:-5]], (k, arm, field)
            assert int(ref['macro_true']) == len(case.macro)
            for field in totals:
                totals[field] += record[field]
    print('Table 3: verified all 18 pairs', totals, flush=True)


def dp_score(case, arm):
    frozen = HERE/'frozen'/K/arm
    origin = HERE/'runs'/K/arm
    pool, = [r for r in rows(frozen/'coverage.tsv') if r['stage']=='pool']
    assert audit.sha(origin/'pool9.nw') == pool['pool_sha256']
    assert audit.sha(origin/'pool9.scores') == pool['weights_sha256']
    nw = audit.read(origin/'pool9.nw').splitlines()
    scores = audit.read(origin/'pool9.scores').splitlines()
    assert len(nw) == len(scores) == 18
    weights = {}
    for j, tag in enumerate(audit.TAGS):
        pair = audit.read_tag(case, origin, tag)
        for i, stage in enumerate(audit.STAGES):
            x = pair[stage]
            assert x.text == nw[2*j+i]
            assert (x.score, *x.values) == tuple(map(int, scores[2*j+i].split()))
            weights.update(x.weights)
    start = frozen/'dp9.nw'
    text = audit.read(start).strip()
    total = sum(weights[t] for _, t in audit.vertices(text, case.bits))
    assert total == int(pool['F9']) == audit.optimum(weights, case.n)
    return total, audit.unrooted(text, case.bits, 'DP'), audit.sha(start)


def spr():
    case = audit.Case(K)
    flat = rows("sim_spr_rounds.tsv")
    assert {r["method"] for r in flat} == {"single","combo"}
    pairs = rows('sim_spr_pairs.tsv')
    assert len(pairs)==3 and {p['arm'] for p in pairs} == set(case.arms)
    for p in pairs:
        arm = p['arm']
        score, start_edges, sha = dp_score(case, arm)
        assert score == int(p['DP']) and sha == p['dp_sha256']
        starts, ends = [], []
        for mode in ('single','combo'):
            folder = HERE/'sim_spr/runs/5000'/K/arm/mode
            trace = rows(folder/'stages.tsv')
            assert trace[0]['stage']=='pool_dp' and trace[-1]['stage']=='final'
            assert audit.unrooted(trace[0]['tree'],case.bits,arm)==start_edges
            starts.append([(r['tree'],r['score']) for r in trace[:2]])
            assert int(trace[0]['score'])==score
            steps = rows(folder/'rounds.tsv')
            exported = [z for z in flat if z["arm"]==arm and z["method"]==mode]
            assert len(steps)==len(exported)
            assert all(all(row[field]==z[field] for field in row) for row,z in zip(steps,exported))
            assert len(steps)==int(p[mode+'_rounds']) and len(trace)==2*len(steps)+2
            before=score
            for i,r in enumerate(steps,1):
                nni, move = trace[2*i-1:2*i+1]
                assert (nni['stage'],move['stage'])==('nni','spr')
                assert int(nni['before'])==before==int(r['start_F'])
                assert max(before,int(nni['score']))==int(move['before'])==int(r['nni_F'])
                assert int(move['score'])==int(r['spr_F'])
                assert int(move['score'])-int(move['before'])==int(move['planned_local'])==int(r['spr_gain'])
                assert int(move['total'])==4*(case.n-2)*(case.n-3)
                if mode=='single':
                    assert int(move['selected'])<=1 and move['planned_local']==move['best_local']
                assert int(move['score'])-before==int(r['total_gain'])
                before=int(move['score'])
            assert sum(int(r['total_gain'])>0 for r in steps)==int(p[mode+'_improving'])
            assert before==int(p[mode+'_F'])==int(trace[-1]['score'])
            for r in trace:
                edges = audit.unrooted(r['tree'],case.bits,mode)
                if arm!='free':
                    assert len(audit.satisfied(edges,case.groups[arm]))==5
            assert edges==audit.unrooted(audit.read(folder/'tree.nw'),case.bits,mode)
            ends.append(edges)
        assert starts[0]==starts[1] and ends[0]==ends[1]
        assert int(p['rounds_saved'])==int(p['single_rounds'])-int(p['combo_rounds'])
        print('Table 4:',arm,'verified DP score',score,'rounds',p['single_rounds'],p['combo_rounds'])


def serial():
    case = audit.Case(K)
    data = [r for r in rows('serial5000/summary.tsv') if r['dataset']==K]
    assert len(data)==4 and {r['arm'] for r in data}=={'original',*case.arms}
    independent = {r['arm']: r for r in rows('serial5000/independent_check.tsv') if r['dataset']==K}
    for row in data:
        arm = row['arm']
        path = HERE/row['tree']
        edges = audit.unrooted(audit.read(path),case.bits,arm)
        assert len(edges & case.target)==int(row['shared_target'])
        for condition, column in [('true','sat_target'), ('random','sat_random')]:
            assert len(audit.satisfied(edges, case.groups[condition]))==int(row[column])
        assert int(row['F'])==int(independent[arm]['verified_independent_F'])
        assert audit.sha(path)==independent[arm]['serial_sha256']
        assert math.isclose(int(row['F'])/case.den,float(row['Q']),rel_tol=1e-12)
        if arm!='original':
            trace=rows(path.parent/'stages.tsv')
            assert trace[-1]['stage']=='final' and trace[-1]['score']==row['F']
            assert int(row['rounds'])==sum(r['stage']=='spr' for r in trace)
            assert audit.unrooted(trace[-1]['tree'],case.bits,arm)==edges
        print('Table 5:',arm,row['F'],'reference and random groups',row['sat_target'],row['sat_random'])


if __name__=='__main__':
    if not __debug__:
        sys.exit('Run without -O to enable the verification assertions.')
    insertion()
    spr()
    serial()
