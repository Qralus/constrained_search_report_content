"""Generate matched full, single-copy SimPhy replicates in an offline Linux i386 VM.
Use --cache for the external SimPhy 1.0.2 image files and --dest for a new directory.
On Linux one may instead run the exact commands in each manifest, then import_simphy.py.
"""
from __future__ import annotations
import argparse,ctypes,gzip,hashlib,io,json,os,pathlib,shutil,subprocess,sys,tarfile,tempfile
from pathlib import Path

ROOT=Path(__file__).resolve().parent
from import_simphy import import_replicate
def specs():
    return [(n,ne,20262100+n,'') for n in [1000,200] for ne in [100000,300000,1000000]]
NGENES=1000
def sha(data):return hashlib.sha256(data).hexdigest()
def unpack_deb(path,names):
    blob=path.read_bytes()
    assert blob.startswith(b'!<arch>\n')
    pos=8
    while pos<len(blob):
        length=int(blob[pos+48:pos+58])
        if blob[pos:pos+4]==b'data':
            with tarfile.open(fileobj=io.BytesIO(blob[pos+60:pos+60+length])) as archive:
                return {name:archive.extractfile(name).read() for name in names}
        pos+=60+length+length%2
    raise ValueError('Missing data file in deb')

def params(n,ne,seed,suffix):
    return f'/bin/simphy -rs 1 -rl f:{NGENES} -rg 1 -sl f:{n} -si f:1 -sb f:0.00001 -sd f:0 -sg f:1 -sp f:{ne} -su f:0.00000001 -lb f:0 -ld f:0 -lt f:0 -lg f:0 -cs {seed} -ot 0 -oc 1 -od 0 -om 0 -op 1 -v 1 -o s{n:04d}_ne{ne}{suffix}'
def init_script(runs):
    rows=['#!/bin/busybox sh','export PATH=/bin','busybox mount -t proc proc /proc','busybox mount -t sysfs sys /sys','busybox mount -t devtmpfs dev /dev','cd /out']
    for args in runs:
        command=params(*args)
        out=command.split()[-1]
        rows += ['echo Starting '+out, f"{command} >{out}.log 2>&1 || {{ busybox cat {out}.log; echo ERROR; exit 1; }}"]
    rows+=['busybox tar -cf - . | busybox gzip -1 > /raw.tar.gz || { echo ERROR; exit 1; }', 'echo DATA-BEGIN','busybox base64 /raw.tar.gz','echo DATA-END','busybox sleep 10']
    return ('\n'.join(rows)+'\n').encode()

def initrd(sim,v86,runs):
    raw=bytearray()
    inode=0
    def pack(name,body=b'',mode=0o100755,major=0,minor=0):
        nonlocal inode
        inode+=1
        nm=name.encode()+b'\0'
        raw.extend(b'070701'+''.join('%08x'%i for i in (inode,mode,0,0,1,0,len(body),0,0,major,minor,len(nm),0)).encode()+nm)
        raw.extend(b'\0'*(-len(raw)%4));raw.extend(body);raw.extend(b'\0'*(-len(raw)%4))
    for name in ['bin','dev','proc','sys','tmp','lib','out','etc']:pack(name,mode=0o40755)
    pack('dev/console',mode=0o20600,major=5,minor=1)
    pack('dev/null',mode=0o20666,major=1,minor=3)
    pack('bin/busybox',unpack_deb(v86/'busy.deb',['./bin/busybox'])['./bin/busybox'])
    for name,body in unpack_deb(v86/'libc.deb',['./lib/i386-linux-gnu/'+lib for lib in ['ld-linux.so.2','libc.so.6','libm.so.6','libpthread.so.0','libdl.so.2']]).items():
        pack('lib/'+Path(name).name,body)
    pack('bin/simphy',sim)
    pack('init',init_script(runs))
    pack('TRAILER!!!',mode=0)
    raw.extend(b'\0'*(-len(raw)%512))
    return gzip.compress(raw,compresslevel=1,mtime=0)
def generate(cache:Path,dest:Path,single):
    if os.name=='nt':
        ctypes.windll.kernel32.SetErrorMode(0x8003)
    sim=(cache/'SimPhy_1.0.2/bin/simphy_lnx32').read_bytes()
    if sha(sim)!='7a7341e204983744656c862b91b16744b94ec6ffbb2183c168f29aedbdb43527':
        raise ValueError('Expected verified project SimPhy 1.0.2 Linux i386 binary')
    v86=cache/'v86'
    assets={f:sha((v86/f).read_bytes()) for f in ['v86.tgz','vmlinuz','seabios.bin','vgabios.bin','libc.deb','busy.deb']}
    dest.mkdir(exist_ok=True,parents=True)
    runs=[single]
    for args in runs:
        child=dest/params(*args).split()[-1]
        if child.exists():raise FileExistsError(child)
    raw=dest/(params(*single).split()[-1]+'.tar.gz')
    if raw.exists():raise FileExistsError(raw)
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        work=Path(tmp)
        with tarfile.open(v86/'v86.tgz') as js:
            for file in ['libv86.mjs','v86.wasm']:
                (work/file).write_bytes(js.extractfile('package/build/'+file).read())
        (work/'initrd.gz').write_bytes(initrd(sim,v86,runs))
        subprocess.run([shutil.which('node'),str(ROOT/'boot.mjs'),str(work),str(v86)],check=True,cwd=work,timeout=1800)
        source=work/'raw.tar.gz'
        with tarfile.open(source,'r:gz') as results:
            for member in results:
                if not member.isfile():continue
                p=pathlib.PurePosixPath(member.name)
                if p.is_absolute() or '..' in p.parts or ':' in member.name or '\\' in member.name:raise ValueError(member.name)
                target=work.joinpath('out',*p.parts)
                target.parent.mkdir(parents=True,exist_ok=True)
                target.write_bytes(results.extractfile(member).read())
        shutil.copyfile(source,raw)
        for args in runs:
            n,ne,seed,suffix=args
            command=params(*args)
            name=command.split()[-1]
            child=dest/name
            proof=import_replicate(work/'out'/name/'1',child,n,NGENES)
            manifest=dict(n_taxa=n,n_gene_trees=NGENES,Ne=ne,seed=seed,model='single-copy ILS only',species_tree='species_tree.nw',gene_trees='genetree.nw',gene_branch_length_unit='expected substitutions per site',species_branch_length_unit='generations',simulator='SimPhy 1.0.2 official simphy_lnx32 under v86 0.5.494',command=command,simphy_sha256=sha(sim),assets_sha256=assets,raw_archive='../'+raw.name,raw_archive_sha256=sha(raw.read_bytes()),sha256=proof['sha256'])
            (child/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
            print(name,proof['normalized_unrooted_rf_mean'],proof['truth_tree_id'],flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--dest',type=Path,required=True)
    parser.add_argument('--only',nargs='+',default=['s0200_ne1000000'],help='For example s1000_ne100000')
    parser.add_argument('--workers', type=int, default=2)
    args=parser.parse_args()
    import concurrent.futures
    selected = [a for a in specs() if not args.only or params(*a).split()[-1] in args.only]
    if not selected: raise ValueError(args.only)
    with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
        tasks=[pool.submit(generate,args.cache.resolve(),args.dest.resolve(),a) for a in selected]
        for task in concurrent.futures.as_completed(tasks):task.result()
