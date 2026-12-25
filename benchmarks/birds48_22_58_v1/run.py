"""Reproduce the paired 48-taxon trial in four strictly serial runs on Windows."""
from pathlib import Path
import sys, json, hashlib, csv, os, time, random, subprocess, datetime, re, math
D=Path(__file__).resolve().parent
ROOT=D.parents[1]
import argparse
sys.path.insert(0, str(ROOT))
from topology import unrooted
def read(p): return p.read_text(encoding='utf-8-sig')
def info(p):return json.loads(read(p))
def dig(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):
    p.parent.mkdir(exist_ok=True,parents=True)
    tmp=p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps(v,ensure_ascii=False,indent=2) if not isinstance(v,str) else v,encoding='utf8')
    tmp.replace(p)
def now():return datetime.datetime.now().astimezone().isoformat(timespec='seconds')
DATA=ROOT/'gene_trees/sh_48_2000_v1'
genes=DATA/'genetree.nw'
manifest=info(DATA/'manifest.json')
taxa=sorted(manifest['taxa'])
bits={k:1<<i for i,k in enumerate(taxa)}
full=sum(bits.values())
def mask(vals):return sum(bits[x] for x in vals)
def names(x):return [t for t in taxa if x & bits[t]]
def as_splits(p):return unrooted(read(p),bits,str(p))
arc=info(D/'selection.json')
ref_tree=ROOT/arc['reference_path']
arms=('original','free','ref','random')
def satisfied(edges,groups):
    return [g for g,(a,b) in groups.items() if any((e&mask(a+b)) in (mask(a),mask(b)) for e in edges)]
def draw():
    assert dig(genes)==manifest['sha256'] and dig(ref_tree)==arc['sha256']
    assert len(taxa)==48 and manifest['n_gene_trees']==2000
    ref=as_splits(ref_tree)
    seed=20261225
    rng=random.Random(seed)
    def reference_sides(part,h):
        s=mask(part)
        return sorted({tuple(names(side&s)) for edge in ref for side in (edge,full^edge) if (side&s).bit_count()==h})
    rejected=[]
    while True:
        draw=rng.sample(taxa,17)
        if reference_sides(draw[4:],5): break
        rejected.append(draw)
    gr={'ref':{},'random':{}}
    for key,part,h in [('G1',draw[:4],2),('G2',draw[4:],5)]:
        gr['random'][key]=[sorted(part[:h]),sorted(part[h:])]
        choices=reference_sides(part,h)
        a=list(rng.choice(choices))
        gr['ref'][key]=[a,sorted(set(part)-set(a))]
    for k,g in gr.items():
        assert len({x for sides in g.values() for side in sides for x in side})==17
        assert [[len(x),len(y)] for x,y in g.values()]==[[2,2],[5,8]]
        raw='id\tA\tB\n'+''.join(i+'\t'+','.join(a)+'\t'+','.join(b)+'\n' for i,(a,b) in g.items())
        p=D/(k+'.tsv')
        assert read(p)==raw
    assert len(satisfied(ref,gr['ref']))==2
    selection=dict(seed=seed,draw=draw,skipped_no_reference_5_8=rejected,reference='BT000001',reference_path=arc['reference_path'],sha256=arc['sha256'],
        groups=gr,matched_on_BT000001={a:satisfied(ref,g) for a,g in gr.items()})
    assert selection == arc, 'Sampling does not match the archived draw'
    print(now(),gr,selection['matched_on_BT000001'],flush=True)
    return gr
def preflight():
    # Require both static builds and their receipts before starting any run.
    if os.name!='nt':
        raise SystemExit('The native rerun uses the checked static Windows builds.')
    from ASTER_PS import build
    build.set_batch_error_mode()
    paths={'upstream':D.parent/'simulation'/'baseline_static'/'astral.exe',
           'ASTER-PS':ROOT/'ASTER_PS'/'bin'/'astral.exe'}
    for key,p in paths.items():
        meta=info(p.with_suffix('.json'))
        if '-static' not in meta['flags'] or meta['exe_sha256']!=dig(p):
            raise RuntimeError(f'Static executable verification failed for {p}')
        build.import_check(meta['imports'])
        print('preflight',key,meta['imports'],dig(p)[:14],flush=True)
    return paths

def run(arm,paths,gr,output):
    from ASTER_PS import build
    folder=output/'runs'/arm
    folder.mkdir(exist_ok=True,parents=True)
    old=arm=='original'
    exe=paths['upstream' if old else 'ASTER-PS']
    cmd=[str(exe),'-i',str(genes),'--mode','4','-u','none','-l','none','--no-log','--verbose','2','--subsample-min','5000','-t','8','-o','tree.nw']
    if not old:cmd+=['--v3-log','stages.tsv']
    constraint=D/(arm+'.tsv')
    if arm in gr:cmd+=['--constraints',str(constraint)]
    record=dict(arm=arm,args=cmd,exe_sha256=dig(exe),input_sha256=dig(genes),groups_sha256=dig(constraint) if arm in gr else '')
    done=folder/'completed.json'
    if done.is_file():
        x=info(done)
        assert all(x[k]==v for k,v in record.items()) and x['tree_sha256']==dig(folder/'tree.nw')
        print('already completed',arm,flush=True)
        return
    record['started']=now()
    write(folder/'start.json',record)
    print(record['started'],'begin',arm,flush=True)
    with (folder/'run.log').open('wb') as err,(folder/'stdout.txt').open('wb') as out:
        t=time.perf_counter()
        proc=subprocess.run(cmd,cwd=folder,env=build.clean_env(),stdout=out,stderr=err,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        record['seconds']=time.perf_counter()-t
    record.update(finished=now(),returncode=proc.returncode)
    write(folder/'elapsed.json',record)
    log=read(folder/'run.log')
    if proc.returncode!=0:raise RuntimeError((arm,proc.returncode,log[-1300:]))
    tree=folder/'tree.nw'
    edges=as_splits(tree)
    assert len(edges)==45 and '#Threads: 8' in log
    sat={k:satisfied(edges,v) for k,v in gr.items()}
    if arm in gr:assert len(sat[arm])==2 and 'Constraint validation: PASS' in log
    record.update(tree_sha256=dig(tree),log_sha256=dig(folder/'run.log'),satisfied=sat,
        batches=log.count('Computing constrained dynamic programming tree (round '),
        rounds=log.count('Performing SPR44 search') if old else sum(r['stage']=='spr' for r in csv.DictReader(read(folder/'stages.tsv').splitlines(),delimiter='\t')),
        shared_with_baseline=len(edges & as_splits(output/'runs/original/tree.nw')))
    write(done,record)
    print(now(),'done',arm,round(record['seconds'],3),sat,record['shared_with_baseline'],flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true',help='Verify both builds without launching them')
    parser.add_argument('--rerun',type=Path,metavar='NEW_DIR',help='Run the four arms in a new directory')
    args=parser.parse_args()
    groups=draw()
    if args.check or args.rerun:
        paths=preflight()
        if not args.check:
            output=args.rerun.resolve()
            output.mkdir(parents=True,exist_ok=False)
            for arm in arms:
                run(arm,paths,groups,output)
