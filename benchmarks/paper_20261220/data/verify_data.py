"""Audit the 6 data sets, including identical species trees across Ne."""
from pathlib import Path
import csv, gzip, hashlib, json, math, re, statistics, sys
from generate import specs, params, ROOT, NGENES, sha
from import_simphy import parse_newick


def tree_splits(text, n, label):
    graph, leaves = parse_newick(text, label)
    assert set(leaves) == {str(i) for i in range(1,n+1)}
    assert len(graph) == 2*n+1-len(graph[0])
    assert len(re.findall(r':[0-9]+\.[0-9]+', text)) in (2*n-2,2*n-1)
    idx = {leaf:1 << (int(s)-1) for s,leaf in leaves.items()}
    full = (1 << n)-1
    splits = set()
    def visit(u, parent):
        if u in idx:return idx[u]
        b = sum(visit(v,u) for v in graph[u] if v != parent)
        if 1 < b.bit_count() < n-1:splits.add(min(b,full^b))
        return b
    assert visit(0,-1)==full and len(splits)==n-3
    return splits


def stats(values):
    q = statistics.quantiles(values,n=100,method='inclusive')
    return dict(mean=statistics.mean(values),sample_sd=statistics.stdev(values),
                population_sd=statistics.pstdev(values),min=min(values),
                **{f'p{k:02d}':q[k-1] for k in (1,5,10,25,50,75,90,95,99)},max=max(values))


def check(root):
    result = []
    trees = {}
    genes = {}
    metrics, summary, matched_truth_sha = [], [], {}
    for spec in sorted(specs()):
        n, ne, seed, _ = spec
        name = params(*spec).split()[-1]
        p = root / name
        meta = json.loads((p/'manifest.json').read_text())
        assert meta['n_taxa'] == n and meta['Ne'] == ne and meta['seed'] == seed
        assert meta['n_gene_trees'] == NGENES and meta['command'] == params(*spec)
        assert sha((p/meta['raw_archive']).read_bytes()) == meta['raw_archive_sha256']
        with gzip.open(p/meta['raw_archive'],'rb') as f:
            while f.read(1024*1024):pass # force verification of end-of-stream checksum
        for fname in ['species_tree.nw','genetree.nw']:
            assert sha((p/fname).read_bytes()) == meta['sha256'][fname]
        proof = json.loads((p/'verification.json').read_text())
        assert proof['all_trees_binary'] and proof['one_gene_per_species_per_locus']
        assert proof['same_taxon_set_every_gene'] and proof['sha256'] == meta['sha256']
        truth = (p/'species_tree.nw').read_text().strip()
        assert matched_truth_sha.setdefault(n,meta['sha256']['species_tree.nw'])==meta['sha256']['species_tree.nw']
        true_splits = tree_splits(truth,n,name)
        assert trees.setdefault(n,true_splits)==true_splits, 'Ne changed species tree'
        lines=(p/'genetree.nw').read_text().splitlines()
        assert len(lines) == NGENES
        rf, unique = [], set()
        for i,line in enumerate(lines,1):
            splits=tree_splits(line,n,f'{name} {i}')
            digest=hashlib.sha256(b''.join(x.to_bytes((n+7)//8,'little') for x in sorted(splits))).hexdigest()
            unique.add(digest)
            distance=len(splits^true_splits)
            rf.append(distance)
            metrics.append(dict(name=name,n=n,Ne=ne,gene_index=i,RF=distance,nRF=distance/(2*(n-3)),
                           shared_internal_splits=len(splits&true_splits),gene_topology_hash=digest))
        assert proof['distinct_unrooted_gene_topologies']==len(unique)
        assert proof['unrooted_rf_mean']==statistics.mean(rf)
        raw=stats(rf)
        normalized=stats([x/(2*(n-3)) for x in rf])
        assert math.isclose(normalized['mean'], proof['normalized_unrooted_rf_mean'],abs_tol=1e-14)
        base=dict(name=name,n=n,Ne=ne,seed=seed,genes=NGENES,truth_id=proof['truth_tree_id'])
        summary.append(dict(**base,**{'RF_'+k:v for k,v in raw.items()},**{'nRF_'+k:v for k,v in normalized.items()}))
        assert meta['sha256']['genetree.nw'] not in genes.setdefault(n,set())
        genes[n].add(meta['sha256']['genetree.nw'])
        result.append(dict(name=name,n=n,Ne=ne,seed=seed,genes=NGENES,
                        truth_id=proof['truth_tree_id'],unrooted_RF=proof['normalized_unrooted_rf_mean'],
                        distinct_gene_topologies=proof['distinct_unrooted_gene_topologies'],RF_stats=raw,nRF_stats=normalized,
                        **meta['sha256']))
        print(name, proof['truth_tree_id'], normalized['mean'],normalized['sample_sd'],normalized['p05'],normalized['p50'],normalized['p95'], flush=True)
    detail = dict(matched_species_trees_including_branch_lengths=True,
                  distinct_gene_tree_files_within_size=True, verified_genes=len(result)*NGENES, inputs=result)

    with (root/'gene_rf.tsv').open(encoding='utf8',newline='') as f:
        records=list(csv.DictReader(f,delimiter='\t'))
    assert len(records)==len(metrics)==6000
    for archived,computed in zip(records,metrics):
        assert all(archived[k]==str(value) for k,value in computed.items())
    print('PASS six SimPhy archives and 6,000 per-gene distances')
    return detail

if __name__=='__main__':
    check(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else ROOT)
