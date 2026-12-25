"""Unmodified upstream and complete ASTER-PS in serial, native process through output file."""
from experiment import *
import importlib.util
_build_spec=importlib.util.spec_from_file_location('sub5000_upstream_build',HERE/'original.py')
_build_mod=importlib.util.module_from_spec(_build_spec)
_build_spec.loader.exec_module(_build_mod)
original=_build_mod.original
from datetime import datetime
import re
import ASTER_PS.build as build

def now():
    return datetime.now().astimezone().isoformat(timespec='seconds')
def dump(p,data):
    tmp=p.with_suffix('.pending')
    tmp.write_text(json.dumps(data,indent=2,ensure_ascii=False),encoding='utf8')
    tmp.replace(p)
def verify_score(d,k,tree,expected):
    # Independent run of the full score on the serialized tree. Excluded from timed interval.
    scorefile=d/'audit.nw'
    scorefile.write_text(tree.strip()+'\n'+tree.strip()+'\n')
    raw,_=native([scorer,inp(k),'-',0,5000,scorefile],d,'rescore.log')
    parts=raw.strip().split('\t')
    assert int(parts[6])==int(parts[7]) and int(parts[20])==audit.Case(k).m
    if expected is not None:assert int(parts[6])==expected
    return int(parts[6])
def preflight():
    global serialexe,upstream,scorer
    serialexe=checked_exe('astral')
    upstream=original()
    assert upstream==HERE/'baseline_static/astral.exe' and upstream.is_file()
    scorer=checked_exe('first8')
def trace(d):
    return list(csv.DictReader((d/'stages.tsv').open(),delimiter='\t'))
def one(k,arm,threads,tag):
    case=audit.Case(k)
    orig=(arm=='original')
    flag='free' if orig else arm
    exe=upstream if orig else serialexe
    base=HERE/tag/k
    d=base/arm
    d.mkdir(parents=True,exist_ok=True)
    verified=d/'verified.json'
    gene=inp(k)
    cmd=[exe,'-i',gene,'--mode','4','-u','none','-l','none','--no-log','--verbose','2',
        '--subsample-min','5000','-t',threads,'-o','tree.nw']
    if not orig:cmd+=['--v3-log','stages.tsv']
    if flag!='free':cmd+=['--constraints',group(k,flag)]
    check=dict(args=list(map(str,cmd)),input_sha256=digest(gene),exe_sha256=digest(exe),
               groups_sha256=digest(group(k,flag)) if flag!='free' else '')
    if verified.exists():
        previous=json.loads(verified.read_text(encoding='utf8'))
        assert all(previous[k]==v for k,v in check.items())
        assert previous['tree_sha256']==digest(d/'tree.nw') and previous['log_sha256']==digest(d/'run.log')
        return previous['row']
    timing=d/'elapsed.json'
    if timing.exists():
        t=json.loads(timing.read_text())
        assert all(t[k]==v for k,v in check.items())
    else:
        print(now(),'Begin',k,arm,flush=True)
        t=dict(**check,started=now())
        dump(d/'start.json',t)
        out,sec=native(cmd,d,'run.log')
        t.update(stopped=now(),seconds=sec)
        dump(timing,t)
        (d/'stdout.txt').write_text(out)
    tree=(d/'tree.nw').read_text().strip()
    edges=audit.unrooted(tree,case.bits,'final')
    log=(d/'run.log').read_text(errors='replace')
    assert f'#Threads: {threads}' in log and '#Initial-rounds: 8' in log and '#Subsequent-rounds: 8' in log
    batches=log.count('Computing constrained dynamic programming tree (round ')
    assert batches>=2
    expected=None
    if orig:
        rounds=log.count('Performing SPR44 search')
        assert rounds>=batches
    else:
        rows=trace(d)
        assert rows[-1]['stage']=='final' and int(rows[-1]['batch'])==batches
        assert audit.unrooted(rows[-1]['tree'],case.bits,'last')==edges
        expected=int(rows[-1]['score'])
        rounds=sum(r['stage']=='spr' for r in rows)
        for b in range(1,batches+1):
            seq=[r for r in rows if int(r['batch'])==b]
            names=[r['stage'] for r in seq]
            assert names.count('ordinary')==8 and names.count('divide')==1 and names.count('pool_dp')==1 and names.count('candidate_nni')==9
            assert 1<=names.count('spr')<=6
            for r in seq:
                e=audit.unrooted(r['tree'],case.bits,'stage')
                if flag!='free':assert len(audit.satisfied(e,case.groups[flag]))==5
                if r['stage']=='spr':
                    assert int(r['total'])==4*(case.n-2)*(case.n-3)
                    assert int(r['score'])-int(r['before'])==int(r['planned_local'])>=int(r['best_local'])
    F=verify_score(d,k,tree,expected)
    before=None
    if not orig:
        raw=base/'original'
        q=json.loads((raw/'verified.json').read_text())['row']
        before=audit.Tree((raw/'tree.nw').read_text(),q['F'],audit.unrooted((raw/'tree.nw').read_text(),case.bits,'original'))
    result=audit.Tree(tree,F,edges)
    measured=audit.metrics(case,flag,result,before,'serial')
    row=dict(dataset=k,n=case.n,Ne=case.ne,genes=case.m,arm=arm,threads=threads,seconds=t['seconds'],
             batches=batches,rounds=rounds,**measured,
             delta_F=0 if orig else F-q['F'],delta_s=0 if orig else t['seconds']-q['seconds'],
             ratio=1 if orig else t['seconds']/q['seconds'],
             tree=str((d/'tree.nw').relative_to(HERE)).replace('\\','/'))
    t.update(tree_sha256=digest(d/'tree.nw'),log_sha256=digest(d/'run.log'),scorer_sha256=digest(scorer),row=row)
    if not orig:t['stages_sha256']=digest(d/'stages.tsv')
    dump(verified,t)
    print(now(),'Done',k,arm,F,batches,rounds,round(t['seconds'],2),row['sat_target'],row['sat_random'],flush=True)
    return row
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--keys',nargs='+',default=['s0200_ne1000000'])
    p.add_argument('--threads',type=int,default=8)
    p.add_argument('--tag',default='rerun5000')
    opts=p.parse_args()
    assert opts.tag.isalnum() and set(opts.keys)<=set(audit.KEYS)
    if opts.tag.casefold() == "serial5000":
        p.error("Choose a fresh --tag to preserve the published serial5000 records")
    preflight()
    rows=[]
    for k in opts.keys:
        for a in ('original', *audit.Case(k).arms):
            rows.append(one(k,a,opts.threads,opts.tag))
            tsv(HERE/opts.tag/'summary.tsv',rows)
if __name__=='__main__':main()

