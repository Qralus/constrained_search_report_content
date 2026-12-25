"""Candidate, reference and scoring checks used by the simulation scripts."""
from __future__ import annotations

import csv
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
BENCH = STUDY.parent
ROOT = BENCH.parent
sys.setrecursionlimit(max(sys.getrecursionlimit(), 5000))
from tree_ops import vertices, optimum, unrooted, threshold

KEYS = [f"s{n:04d}_ne{ne}" for n in (200, 1000)
        for ne in (100000, 300000, 1000000)]
TAGS = [f"T{i}" for i in range(8)] + ["D"]
STAGES = ("raw", "nni")
def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    return path.read_text(encoding="utf-8-sig")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def record(path, fields):
    lines = read(path).splitlines()
    check(len(lines) == 1 and len(lines[0].split("\t")) == fields, f"Bad row in {path}")
    return lines[0].split("\t")


def groups(file, bits):
    data = {}
    with file.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sides = []
            for field in ("A", "B"):
                labels = row[field].split(",")
                check(len(labels) >= 2 and len(labels) == len(set(labels)), f"{file} {row}")
                sides.append(sum(bits[x] for x in labels))
            check(not sides[0] & sides[1] and row["id"] not in data, f"{file} {row}")
            data[row["id"]] = tuple(sides)
    check(len(data) == 5, f"{file} should have five groups")
    return data


def satisfied(edges, restrictions):
    # The unconstrained taxa on either side of the edge are immaterial.
    return [name for name, (a, b) in restrictions.items()
            if any((x & (a | b)) in (a, b) for x in edges)]


class Case:
    def __init__(self, key):
        self.key = key
        check(key in KEYS, key)
        self.kind = "true"
        self.arms = ("free", self.kind, "random")
        source = STUDY / "data" / key
        manifest = json.loads(read(source / "manifest.json"))
        self.n = n = manifest["n_taxa"]
        self.m = manifest["n_gene_trees"]
        self.ne = manifest["Ne"]
        check((n, self.m) == (int(key[1:5]), 1000), key)
        check(key == f"s{n:04d}_ne{self.ne}", key)
        self.den = self.m * math.comb(n, 4)
        labels = manifest.get("taxa", list(map(str, range(1, n+1))))
        self.bits = {x: 1 << i for i, x in enumerate(labels)}
        check(len(self.bits) == len(labels) == n, key + " species list")
        path, digest = source / "species_tree.nw", manifest["sha256"]["species_tree.nw"]
        check(sha(path) == digest, key + " target tree checksum")
        self.target = unrooted(read(path), self.bits, str(path))
        self.macro = threshold(self.target, n, 20)
        prefix = key.split("_")[0]
        self.groups = {a: groups(STUDY / f"groups/{prefix}_{a}.tsv", self.bits)
                       for a in self.arms[1:]}
        check(len(satisfied(self.target, self.groups[self.kind])) == 5, key + " target groups")
        self.seen = {}  # score of each unordered tripartition across all arms of this input

    def meta(self, arm):
        return dict(dataset=self.key, n=self.n, Ne=self.ne, genes=self.m, arm=arm,
                    target_type="truth")


@dataclass
class Tree:
    text: str
    score: int
    edges: frozenset
    values: tuple = ()
    weights: dict | None = None


def candidate(case, text, score, values, label):
    check(0 <= score <= case.den and len(values) == case.n-1 and values[0] == 0
          and sum(values) == score, label + " preorder/score mismatch")
    weights = {}
    for pos, tri in vertices(text, case.bits):
        value = values[pos]
        check(case.seen.setdefault(tri, value) == value, label + " repeated score mismatch")
        weights[tri] = value
    return Tree(text, score, unrooted(text, case.bits, label), values, weights)


def read_tag(case, folder, tag):
    f = folder / (tag + ".tsv")
    row = record(f, 21)
    order = row[12].split(",")
    check(row[:2] == [tag, "1"] and int(row[20]) == case.m and len(order) == case.n
          and set(order) == case.bits.keys(), f"{f} wrong candidate ID/batch/genes/order")
    return {stage: candidate(case, row[8+j], int(row[6+j]), tuple(map(int, row[10+j].split())),
                             f"{f} {stage}") for j, stage in enumerate(STAGES)}


def metrics(case, arm, tree, free, label):
    hits = {a: satisfied(tree.edges, g) for a, g in case.groups.items()}
    if arm != "free":
        check(len(hits[arm]) == 5, f"{label} only satisfied {hits[arm]}")
    denominator = 2*(case.n-3)
    rf = len(tree.edges ^ case.target)
    row = dict(F=tree.score, denominator=case.den, Q=tree.score/case.den,
               Q_pct=100*tree.score/case.den, required=0 if arm=="free" else 5,
               satisfied="" if arm=="free" else len(hits[arm]), sat_target=len(hits[case.kind]),
               sat_random=len(hits["random"]), target_ids=",".join(hits[case.kind]),
               random_ids=",".join(hits["random"]), splits=len(tree.edges),
               shared_target=len(case.target & tree.edges), RF_target=rf, nRF_target=rf/denominator,
               macro_found=len(threshold(tree.edges, case.n, 20)), macro_hits=len(case.macro & tree.edges),
               macro_target=len(case.macro))
    if free is not None:
        rf_free = len(tree.edges ^ free.edges)
        delta = tree.score - free.score
        row.update(shared_free=len(tree.edges & free.edges), RF_free=rf_free,
                   nRF_free=rf_free/denominator, F_free=free.score, delta_F_free=delta,
                   delta_pp_free=100*delta/case.den)
    return row


def coverage(case, arm, candidates, dp):
    for stage, stages in (("raw", ("raw",)), ("nni", ("nni",)), ("pool", STAGES)):
        row = dict(**case.meta(arm), stage=stage, target_splits=len(case.target),
                   target_macro=len(case.macro))
        def sets(k):
            trees = {candidates[tag][s].edges for tag in TAGS[:k] for s in stages}
            edges = frozenset().union(*trees)
            return dict(trees=trees, macro_trees={threshold(t, case.n, 20) for t in trees},
                        splits=edges, hits=edges & case.target, macro=threshold(edges, case.n, 20),
                        macro_hits=edges & case.macro)
        left = sets(8)
        for col, group in left.items():
            row[col+"_8"] = len(group)
        if "D" in candidates:
            right = sets(9)
            for col, group in right.items():
                row[col+"_9"] = len(group)
                row[col+"_added"] = len(group - left[col])
            if 9 in dp and stage == "pool":
                new = dp[9].edges & (right["splits"] - left["splits"])
                row.update(new_in_dp9=len(new), new_hits_in_dp9=len(new & case.target),
                           new_macro_in_dp9=len(threshold(new, case.n, 20)),
                           new_macro_hits_in_dp9=len(new & case.macro))
        yield row


