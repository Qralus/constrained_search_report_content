"""Independent four-point check of support.py using root-to-leaf bit strings."""
import csv
import json
import re
from pathlib import Path
from itertools import combinations

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]/'paper_20261220'


def rows(name):
    with (HERE/(name+'.tsv')).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def distances(text, n, wanted, selected_sets):
    # Topological distance in the displayed binary tree: each '0' or '1'
    # denotes a left or right downward edge, including the displayed root.
    path = 1
    traces = {}
    seen = set()
    for token in re.findall(r'[(),]|\d+', re.sub(r':[^,();]+','',text)):
        if token == '(':
            path <<= 1
        elif token == ',':
            assert path % 2 == 0
            path += 1
        elif token == ')':
            assert path % 2 == 1
            path >>= 1
        else:
            assert token not in seen
            seen.add(token)
            if token in wanted:
                traces[token] = path
    assert path == 1 and len(seen) == n and traces.keys() == wanted
    dist = {}
    for labels in selected_sets:
        for a,b in combinations(labels,2):
            x,y = traces[a],traces[b]
            if x < y:
                x,y = y,x
            gap = x.bit_length()-y.bit_length()
            dist[a,b] = dist[b,a] = gap + 2*((x>>gap)^y).bit_length()
    return dist


def quartet(d,a,b,c,e):
    s = d[a,b]+d[c,e]
    t = d[a,c]+d[b,e]
    u = d[a,e]+d[b,c]
    assert (s < t == u) or (t < s == u) or (u < s == t)
    return int(s < t)


if __name__ == '__main__':
    archive = rows('quartets')
    counts = {(r['dataset'],int(r['gene_index'])):r for r in rows('per_gene')}
    checked = {}
    for src in rows('input_hashes'):
        k,n = src['dataset'],int(src['n'])
        folder = PAPER/'data'/k
        keys = [(r['mode']+'_'+r['group_id'], *r['A_pair'].split(','), *r['B_pair'].split(','))
                for r in archive if r['dataset']==k]
        assert len(keys)==416
        selected_sets = [sorted({x for g,*q in keys if g==label for x in q}) for label in {i[0] for i in keys}]
        wanted = {x for s in selected_sets for x in s}
        ref = distances((folder/'species_tree.nw').read_text(encoding='utf8'),n,wanted,selected_sets)
        assert [quartet(ref,*q) for _,*q in keys] == [int(r['truth_satisfied']) for r in archive if r['dataset']==k]
        totals = [0]*416
        with (folder/'genetree.nw').open(encoding='utf8') as f:
            for i,line in enumerate(f,1):
                dd = distances(line,n,wanted,selected_sets)
                qsum = {}
                for j,(g,a,b,c,d) in enumerate(keys):
                    value = quartet(dd,a,b,c,d)
                    totals[j] += value
                    qsum[g] = qsum.get(g,0)+value
                assert all(count==int(counts[k,i][g+'_quartets']) for g,count in qsum.items())
        assert i==1000
        assert totals==[int(r['supporting_genes']) for r in archive if r['dataset']==k]
        checked[k]=dict(trees=i,truth_quartets=len(keys),gene_quartets=i*len(keys),status='PASS')
        print('PASS',k,flush=True)
    assert len(checked)==6
    print('PASS', sum(r['gene_quartets'] for r in checked.values()),'four-point comparisons')
