"""First-batch DP to NNI + single SPR or SPR DP. Only simulations, one case per invocation."""
import argparse,csv,json,sys,subprocess,time
from pathlib import Path
from build_probe import build,HERE,ROOT
PARENT=HERE.parent
sys.path.insert(0,str(PARENT))
from experiment import audit,inp,group,tsv,digest

def read(path):
    with path.open(encoding='utf-8-sig') as h:
        return list(csv.DictReader(h,delimiter='\t'))
def js(path):
    return json.loads(path.read_text(encoding='utf8'))
def save(path,obj):
    path.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
def require(cond,why):
    if not cond:raise ValueError(why)
def batch(path):
    with path.open(encoding='utf-8-sig') as h:
        for r in csv.DictReader(h,delimiter='\t'):
            if r['batch']!='1':break
            if r['stage'] in ('pool_dp','nni','spr') and r.get('tree','').endswith(';'):
                yield r
def source(k,a,minimum,case):
    require(minimum==5000,'Only the full-data candidate set is distributed')
    folder=PARENT/'frozen'/k/a
    origin=PARENT/'runs'/k/a
    stats=folder/'coverage.tsv'
    records=[r for r in read(stats) if r['dataset']==k and r['arm']==a and r['stage']=='pool']
    require(len(records)==1,f'No unique frozen pool for {k} {a}')
    record=records[0]
    nw,values=origin/'pool9.nw',origin/'pool9.scores'
    require(digest(nw)==record['pool_sha256'] and digest(values)==record['weights_sha256'],'pool hashes')
    require(len(nw.read_text().splitlines())==18,'require 8+1 pool with 18 inputs')
    path=folder/'dp9.nw'
    text=path.read_text().strip()
    edges=audit.unrooted(text,case.bits,'8+1 DP')
    if a!='free':require(len(audit.satisfied(edges,case.groups[a]))==5,'invalid DP')
    # Independent reconstruction of the score and optimum from all 18 original tripartition lists.
    weights={}
    for tag in audit.TAGS:
        for cand in audit.read_tag(case,origin,tag).values():
            weights.update(cand.weights)
    observed=sum(weights[t] for _,t in audit.vertices(text,case.bits))
    require(observed==int(record['F9'])==audit.optimum(weights,case.n),'DP exact score')
    return path,observed,edges,record

def check_vs_production(folder,seq,case,mode):
    if not (folder/'stages.tsv').is_file():return []
    got={(r['stage'],r['index']):r for r in seq}
    checks=[]
    for ref in batch(folder/'stages.tsv'):
        key=ref['stage'],ref['index']
        if key not in got:continue
        r=got[key]
        ordered=r['tree']==ref['tree']
        topology=audit.unrooted(r['tree'],case.bits,'probe')==audit.unrooted(ref['tree'],case.bits,'production')
        scores=all(r[f]==ref[f] for f in ('before','score','total','legal','selected','best_local','planned_local'))
        checks.append(dict(source=str(folder.relative_to(ROOT)),mode=mode,stage=key[0],index=key[1],
                           reference_F=ref['score'],probe_F=r['score'],same_splits=int(topology),same_order=int(ordered),
                           same_scores_and_moves=int(scores)))
        require(topology and scores,('production comparison',checks[-1]))
    return checks

def validate(case,arm,mode,wd,reference,initial,expected,maximum):
    seq=read(wd/'stages.tsv')
    require(seq[0]['stage']=='pool_dp' and seq[-1]['stage']=='final','trace endpoints')
    require(int(seq[0]['score'])==expected and audit.unrooted(seq[0]['tree'],case.bits,'DP')==initial,'start')
    require((wd/'tree.nw').read_text().strip()==seq[-1]['tree'],'final Newick')
    require(all(x['batch']=='1' for x in seq),'one batch')
    for x in seq:
        edges=audit.unrooted(x['tree'],case.bits,'stage')
        if arm!='free':require(len(audit.satisfied(edges,case.groups[arm]))==5,'invalid stage tree')
    rounds=[]; current=expected; prior=seq[0]
    if mode in ('score','nni'):
        require(len(seq)==(2 if mode=='score' else 3),'quick check')
        if mode=='nni':
            require(seq[1]['stage']=='nni' and int(seq[1]['before'])==expected,'NNI starting score')
            if int(seq[1]['score'])>current:prior=seq[1];current=int(prior['score'])
        status=mode+'_only'
    else:
        require(4<=len(seq)<=2*maximum+2 and len(seq)%2==0,'stage count')
        for i in range(1,len(seq)//2):
            x,y=seq[2*i-1:2*i+1]
            require(x['stage']=='nni' and y['stage']=='spr' and int(x['index'])==int(y['index'])==i,'round sequence')
            require(current==int(x['before']) and max(current,int(x['score']))==int(y['before']),'NNI chain')
            require(int(y['total'])==4*(case.n-2)*(case.n-3) and int(y['legal'])<=int(y['total']),'SPR scan count')
            start=int(y['before']);finish=int(y['score'])
            require(finish-start==int(y['planned_local'])>=int(y['best_local'])>=0,'SPR gain')
            if mode=='single':require(int(y['selected'])<=1 and y['best_local']==y['planned_local'],'single mode')
            if rounds:require(rounds[-1]['total_gain']>0,'passed stopping point')
            rounds.append(dict(round=i,start_F=current,nni_F=start,spr_F=finish,nni_gain=start-current,
                               spr_gain=finish-start,total_gain=finish-current,nni_seconds=x['seconds'],
                               spr_seconds=y['seconds'],**{f:y[f] for f in ('total','legal','selected','best_local','planned_local')}))
            current=finish;prior=y
        status='no_improvement' if rounds[-1]['total_gain']==0 else 'limit'
        require(status!='limit' or len(rounds)==maximum,'unexpected termination')
        tsv(wd/'rounds.tsv',rounds)
    require(int(seq[-1]['score'])==current and seq[-1]['tree']==prior['tree'],'final state')
    checked=[]
    for folder in reference:
        checked+=check_vs_production(folder,seq,case,mode)
    if checked:tsv(wd/'production_check.tsv',checked)
    return dict(F_start=expected,F_final=current,gain=current-expected,rounds=len(rounds),
                improving_rounds=sum(x['total_gain']>0 for x in rounds),stop=status,
                moves=sum(int(x['selected']) for x in rounds),multi_rounds=sum(int(x['selected'])>1 for x in rounds),
                seconds_nni=sum(float(x['nni_seconds']) for x in rounds),
                seconds_spr=sum(float(x['spr_seconds']) for x in rounds),
                matching_production_rows=len(checked),stages_sha256=digest(wd/'stages.tsv'),tree_sha256=digest(wd/'tree.nw'))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dataset',required=True,choices=['s0200_ne1000000'])
    p.add_argument('--arm',required=True,choices=('free','true','random'))
    p.add_argument('--minimum',type=int,choices=(5000,),default=5000)
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--limit',type=int,default=6)
    p.add_argument('--mode',choices=('both','combo','single','score','nni'),default='score')
    p.add_argument('--label',default='rerun')
    opt=p.parse_args()
    require(opt.label.isascii() and opt.label.replace('-','').replace('_','').isalnum(),'use a simple label')
    require(0<opt.threads<=1000 and 0<opt.limit<=10000,'threads and limit')
    exe=build.checked_exe('restart')
    meta=js(exe.with_suffix('.json'))
    require(all(digest(build.HERE/f)==h for f,h in meta['source_sha256'].items()),'source changed; rebuild')
    k,a,minimum=opt.dataset,opt.arm,opt.minimum
    case=audit.Case(k)
    path,expected,initial,record=source(k,a,minimum,case)
    require(opt.label.casefold()!='runs','Use a fresh label to preserve the archived runs')
    prod={'combo':PARENT/'full'/k/a}
    base=HERE/opt.label/str(minimum)/k/a
    modes=['combo','single'] if opt.mode=='both' else [opt.mode]
    summaries=[]
    for mode in modes:
        destination=base/mode
        cmd=[exe,inp(k),group(k,a),path,expected,opt.threads,opt.limit,mode]
        identity=dict(minimum=minimum,dataset=k,arm=a,mode=mode,threads=opt.threads,limit=opt.limit,
                      args=list(map(str,cmd)),input_sha256=digest(cmd[1]),groups_sha256=digest(cmd[2]) if a!='free' else '',
                      exe_sha256=digest(exe),dp_sha256=digest(path),pool_sha256=record['pool_sha256'])
        if destination.exists():
            done=js(destination/'verified.json')
            require(all(done[k]==v for k,v in identity.items()) and digest(destination/'stages.tsv')==done['stages_sha256']
                    and digest(destination/'tree.nw')==done['tree_sha256'],'choose a new --label')
            elapsed=done['wall_seconds']
        else:
            destination.mkdir(parents=True)
            save(destination/'start.json',identity)
            print('Start',destination,flush=True)
            start=time.perf_counter()
            with (destination/'run.log').open('wb') as err,(destination/'tree.nw').open('wb') as out:
                job=subprocess.run(identity['args'],cwd=destination,env=build.clean_env(),stdout=out,stderr=err)
            elapsed=time.perf_counter()-start
            require(job.returncode==0,(job.returncode,(destination/'run.log').read_text(errors='replace')[-1000:]))
        reference=[] if mode=='single' else list(prod.values())
        info=validate(case,a,mode,destination,reference,initial,expected,opt.limit)
        proof=dict(**identity,**info,wall_seconds=elapsed)
        save(destination/'verified.json',proof)
        summaries.append({k:v for k,v in proof.items() if k!='args'})
        tsv(destination/'summary.tsv',[summaries[-1]])
        print('Verified',mode,info,flush=True)
    if len(modes)==2:
        x,y=[read(base/m/'stages.tsv') for m in modes]
        for i in (0,1):
            require(all(x[i][f]==y[i][f] for f in ('stage','score','tree')),'different ordered DP or first NNI')
        require(all(x[2][f]==y[2][f] for f in ('total','legal','best_local','before')),'first scan')
        tsv(base/'paired.tsv',summaries)

if __name__=='__main__':main()
