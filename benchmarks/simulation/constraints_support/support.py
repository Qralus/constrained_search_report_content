"""Per-gene edge and quartet evidence for the six fixed SimPhy datasets.

Read-only package check. Compare the recomputed rows to the supplied evidence.
"""
from __future__ import annotations
import csv
import hashlib
import json
from itertools import combinations
from pathlib import Path
import re
from statistics import mean

OUT = Path(__file__).resolve().parent
PAPER = OUT.parents[1] / 'paper_20261220'
GROUPS = PAPER / 'groups'
MODES = ('true', 'random')
SIZES = ((2, 2), (2, 3), (3, 4), (4, 4), (5, 6))
RE = re.compile(r'\(|\)|(?<=[(,])\d+')
OUTPUTS = dict(summary=[], groups=[], quartets=[], pairing=[], per_gene=[], input_hashes=[])


def check(ok, context):
    if not ok:
        raise ValueError(context)


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ratio(hits, total):
    return hits/total if total else None


def bits(labels):
    return sum(1 << (x-1) for x in labels)


def join(items):
    return ','.join(map(str, items))


def parse(text, domain, projected):
    """Numeric binary Newick from these hash-checked SimPhy files only.

    Repeated edges that project to the same split need only be counted once.
    """
    stack, edges, seen = [], set(), 0
    for token in RE.findall(text):
        if token == '(':
            stack.append(0)
            continue
        if token == ')':
            node = stack.pop()
            if not stack:
                check(node == (seen & projected), 'Invalid root')
                continue
        else:
            leaf = 1 << (int(token)-1)
            check(leaf & domain and not (seen & leaf), 'Unexpected or duplicate leaf '+token)
            seen |= leaf
            node = leaf & projected
        if node:
            stack[-1] |= node
            edges.add(node)
    check(not stack and text.strip().endswith(';'), 'Invalid tree end')
    return seen, edges


class Group:
    def __init__(self, raw, mode, seed):
        self.mode, self.gid, self.seed = mode, raw['id'], seed
        self.name = mode+'_'+self.gid
        self.A, self.B = (tuple(map(int, raw[field].split(','))) for field in ('A','B'))
        self.a, self.b = bits(self.A), bits(self.B)
        self.mask = self.a | self.b
        self.labels = [(x,y) for x in combinations(self.A,2) for y in combinations(self.B,2)]
        self.masks = [(bits(x),bits(y)) for x,y in self.labels]
        self.allq = (1 << len(self.masks))-1
        self.cache = {}
        self.members = dict(group_id=self.gid, A=join(self.A), B=join(self.B), n_A=len(self.A), n_B=len(self.B))

    def edge_match(self, side):
        """Bit j is set when this edge separates the two pairs for quartet j."""
        if side not in self.cache:
            self.cache[side] = sum(1 << j for j, (a,b) in enumerate(self.masks) if (side & (a|b)) in (a,b))
        return self.cache[side]

    def score(self, present, edges):
        sides = {e & self.mask for e in edges}
        full = (present & self.mask) == self.mask
        ok = int(self.a in sides or self.b in sides) if full else None
        eligible = self.allq if full else sum(1<<i for i,(a,b) in enumerate(self.masks)
                                              if (present & (a|b)) == (a|b))
        covered = 0
        for side in sides:
            covered |= self.edge_match(side)
        covered &= eligible
        check(not full or ok == int(covered == self.allq), f'Edge vs complete quartet discrepancy for {self.name}')
        return ok, covered, eligible


def definitions(n):
    prefix=f's{n:04d}'
    groups, members, hashes = {}, {}, {}
    for mode in MODES:
        path = GROUPS/f'{prefix}_{mode}.tsv'
        rows = read(path)
        meta = json.loads(path.with_suffix('.json').read_text(encoding='utf8'))
        hashes[mode] = sha(path)
        check(len(rows) == len(meta['events']) == 5, path)
        groups[mode], members[mode] = [], set()
        for i, (row, event) in enumerate(zip(rows,meta['events'])):
            g = Group(row, mode, meta['seed'])
            check(g.gid == event['id'] == 'G'+str(i+1), path)
            check((len(g.A),len(g.B)) == SIZES[i] and list(g.A)==event['A'] and list(g.B)==event['B'], path)
            people = set(g.A+g.B)
            check(len(people) == len(g.A)+len(g.B) and not (members[mode] & people), path)
            check(min(people)>=1 and max(people)<=n, path)
            members[mode] |= people
            groups[mode].append(g)
        check(len(members[mode])==35 and sum(len(g.labels) for g in groups[mode])==208, path)
    common = members['true'] & members['random']
    for g,h in zip(groups['true'],groups['random']):
        shared = set(g.A+g.B)&set(h.A+h.B)
        OUTPUTS['pairing'].append(dict(n=n, group_id=g.gid, n_A=len(g.A), n_B=len(g.B),
            true_A=join(g.A), true_B=join(g.B), random_A=join(h.A), random_B=join(h.B),
            paired_size=int((len(g.A),len(g.B))==(len(h.A),len(h.B))), quartets=len(g.labels),
            same_taxon_set=int(g.mask==h.mask), shared_n=len(shared), shared_species=join(sorted(shared)),
            whole_set_shared_n=len(common), whole_set_shared_species=join(sorted(common))))
    return groups, bits(members['true'] | members['random']), hashes


def one_dataset(n, ne, groups, focus, files, archived):
    k=f's{n:04d}_ne{ne}'
    d=PAPER/'data'/k
    manifest=json.loads((d/'manifest.json').read_text(encoding='utf8'))
    genes, tree=d/'genetree.nw', d/'species_tree.nw'
    gsha, tsha=sha(genes),sha(tree)
    check(manifest['sha256']['genetree.nw']==gsha and manifest['sha256']['species_tree.nw']==tsha,k)
    check(n==manifest['n_taxa'] and ne==manifest['Ne'] and manifest['n_gene_trees']==1000,k)
    domain=(1<<n)-1
    truth=parse(tree.read_text(encoding='utf8'),domain,focus)
    check(truth[0] == domain,k)
    base=dict(dataset=k,n=n,Ne=ne)
    records={g:[] for mode in MODES for g in groups[mode]}
    missing=0
    with genes.open(encoding='utf8') as f:
        for i,line in enumerate(f,1):
            parsed=parse(line,domain,focus)
            missing += int(parsed[0] != domain)
            row=dict(**base,gene_index=i)
            original=archived[k,i]
            for mode in MODES:
                booleans=[]
                for g in groups[mode]:
                    r=g.score(*parsed)
                    records[g].append(r)
                    ok,hit,eligible=r
                    if ok is not None:
                        check(ok == int(original[g.name]),(k,i,g.name))
                    row[g.name]=ok
                    row[g.name+'_quartets']=hit.bit_count()
                    row[g.name+'_eligible']=eligible.bit_count()
                    booleans.append(ok)
                row[mode+'_all5']=None if None in booleans else int(all(booleans))
            OUTPUTS['per_gene'].append(row)
    check(i==1000,k)
    OUTPUTS['input_hashes'].append(dict(**base, gene_count=i, genes_missing_any_taxon=missing,
        genetree_sha256=gsha, species_tree_sha256=tsha, true_tsv_sha256=files['true'], random_tsv_sha256=files['random']))
    OUTPUTS['summary'].append(dict(**base,mode='free',group_count=0,gene_count=i,participating_taxa=0,quartets=0))
    for mode in MODES:
        local=[]
        for g in groups[mode]:
            ok,tq,possible=g.score(*truth)
            check(possible==g.allq,k)
            samples=records[g]
            good=sum(1 for result,_,_ in samples if result==1)
            eligible=sum(1 for result,_,_ in samples if result is not None)
            matches=sum(h.bit_count() for _,h,_ in samples)
            tested=sum(t.bit_count() for _,_,t in samples)
            qrows=[]
            for j,(a,b) in enumerate(g.labels):
                mask=1<<j
                count=sum(bool(z & mask) for _,z,_ in samples)
                total=sum(bool(z & mask) for _,_,z in samples)
                qrows.append(dict(**base, mode=mode, group_id=g.gid, quartet_id=j+1, A_pair=join(a), B_pair=join(b),
                             truth_satisfied=int(bool(tq&mask)), supporting_genes=count, comparable_genes=total,
                             proportion=ratio(count,total)))
            check(matches==sum(x['supporting_genes'] for x in qrows) and tested==sum(x['comparable_genes'] for x in qrows),k)
            check(tq.bit_count()==sum(x['truth_satisfied'] for x in qrows),k)
            OUTPUTS['quartets'].extend(qrows)
            local.append(dict(**base,mode=mode,**g.members,source_seed=g.seed,truth_satisfied=ok,
                supporting_genes=good,comparable_genes=eligible,noncomparable_genes=i-eligible,
                proportion=ratio(good,eligible),quartets=len(g.labels),quartet_matches=matches,
                quartet_eligible=tested,quartet_proportion=ratio(matches,tested),
                truth_quartet_matches=tq.bit_count(),truth_quartet_proportion=ratio(tq.bit_count(),len(g.labels))))
        OUTPUTS['groups'].extend(local)
        together=[all(row[j][0] for row in (records[g] for g in groups[mode]))
                  for j in range(i) if all(records[g][j][0] is not None for g in groups[mode])]
        sums={field:sum(row[field] for row in local) for field in
              ('quartets','quartet_matches','quartet_eligible','truth_quartet_matches')}
        OUTPUTS['summary'].append(dict(**base,mode=mode,group_count=5,gene_count=i,participating_taxa=35,
            truth_satisfied_groups=sum(x['truth_satisfied'] for x in local),
            mean_group_proportion=mean(x['proportion'] for x in local),
            all_groups_genes=sum(together),all_groups_eligible=len(together),
            all_groups_proportion=ratio(sum(together),len(together)),
            **sums,quartet_proportion=ratio(sums['quartet_matches'],sums['quartet_eligible']),
            truth_quartet_proportion=ratio(sums['truth_quartet_matches'],sums['quartets']),
            equal_group_quartet_proportion=mean(x['quartet_proportion'] for x in local),
            truth_equal_group_quartet_proportion=mean(x['truth_quartet_proportion'] for x in local)))
    print(k,'verified',i,'gene trees; missing',missing,flush=True)



def main():
    archived={(row['dataset'],int(row['gene_index'])):row for row in read(OUT/'per_gene.tsv')}
    check(len(archived)==6000,'Archived tree count')
    for n in (200,1000):
        groups,focus,files=definitions(n)
        for ne in (100000,300000,1000000):
            one_dataset(n,ne,groups,focus,files,archived)
        check(len({x['species_tree_sha256'] for x in OUTPUTS['input_hashes'] if x['n']==n})==1,n)
    for name,count in zip(OUTPUTS,(18,60,2496,10,6000,6)):
        data=OUTPUTS[name]
        check(len(data)==count,name)
        if name=='pairing' and not (OUT/'pairing.tsv').is_file():
            continue
        old=read(OUT/(name+'.tsv'))
        check(len(old)==count,name)
        for i,(left,right) in enumerate(zip(data,old)):
            for field,val in left.items():
                check(right[field]==('' if val is None else str(val)),(name,i,field,val,right[field]))
    print('PASS 60,000 group-by-gene comparisons and 2,496 quartet rows',flush=True)


if __name__=='__main__':
    main()
