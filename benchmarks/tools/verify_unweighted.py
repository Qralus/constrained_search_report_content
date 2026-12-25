#!/usr/bin/env python3
"""Independently verify the 48-taxon, 2,000-gene unweighted ASTRAL baseline.

This script ignores every branch length and support annotation. It constructs
unit-edge path distances and applies the four-point condition to all quartets.
It does not use ASTRAL's coloring or tripartition recurrences. Run it separately
after the timed baseline process; verification_seconds is not baseline time.
"""

from __future__ import annotations

import argparse
from collections import deque
from itertools import combinations
import json
from pathlib import Path
import re
import sys
from time import perf_counter

import numpy as np


EXPECTED_TAXA = 48
EXPECTED_GENE_TREES = 2000
TOKEN = re.compile(r"\s+|\[[^\]]*\]|'(?:[^']|'')*'|[(),:;]|[^\s(),:;\[\]']+")


def parse_newick(text: str, context: str) -> tuple[list[list[int]], dict[str, int]]:
    """Parse one binary Newick tree, retaining only its graph and leaf names."""
    tokens: list[str] = []
    end = 0
    for match in TOKEN.finditer(text):
        if match.start() != end:
            raise ValueError(f"{context}: unsupported Newick syntax at character {end}")
        token = match.group()
        end = match.end()
        if not token.isspace() and not token.startswith("["):
            tokens.append(token)
    if end != len(text):
        raise ValueError(f"{context}: incomplete Newick token at character {end}")

    position = 0
    adjacency: list[list[int]] = []
    leaves: dict[str, int] = {}

    def peek() -> str | None:
        return tokens[position] if position < len(tokens) else None

    def subtree() -> int:
        nonlocal position
        node = len(adjacency)
        adjacency.append([])
        children: list[int] = []
        if peek() == "(":
            position += 1
            children.append(subtree())
            while peek() == ",":
                position += 1
                children.append(subtree())
            if peek() != ")":
                raise ValueError(f"{context}: missing closing parenthesis")
            position += 1
            for child in children:
                adjacency[node].append(child)
                adjacency[child].append(node)

        label = None
        if peek() is not None and peek() not in {",", ")", ":", ";", "("}:
            label = tokens[position]
            position += 1
            if label.startswith("'"):
                label = label[1:-1].replace("''", "'")
        if peek() == ":":
            position += 1
            if peek() is None or peek() in {"(", ")", ",", ":", ";"}:
                raise ValueError(f"{context}: missing branch-length token")
            position += 1  # Deliberately ignore the recorded branch length.

        if children:
            allowed = {2, 3} if node == 0 else {2}
            if len(children) not in allowed:
                raise ValueError(f"{context}: tree is not binary (node {node})")
        else:
            if not label:
                raise ValueError(f"{context}: leaf without a name")
            if label in leaves:
                raise ValueError(f"{context}: repeated leaf name {label!r}")
            leaves[label] = node
        return node

    if not tokens:
        raise ValueError(f"{context}: empty tree")
    subtree()
    if peek() != ";" or position + 1 != len(tokens):
        raise ValueError(f"{context}: expected exactly one semicolon-terminated tree")
    return adjacency, leaves


def leaf_distances(
    adjacency: list[list[int]], leaves: dict[str, int], taxa: list[str]
) -> np.ndarray:
    """Compute exact integer path distances with each graph edge weighted one."""
    distances = np.empty((len(taxa), len(taxa)), dtype=np.int16)
    leaf_nodes = [leaves[taxon] for taxon in taxa]
    for row, source in enumerate(leaf_nodes):
        distance = [-1] * len(adjacency)
        distance[source] = 0
        queue = deque([source])
        while queue:
            node = queue.popleft()
            for neighbor in adjacency[node]:
                if distance[neighbor] == -1:
                    distance[neighbor] = distance[node] + 1
                    queue.append(neighbor)
        distances[row] = [distance[node] for node in leaf_nodes]
    return distances


def quartet_topologies(
    distances: np.ndarray, quartets: np.ndarray, context: str
) -> np.ndarray:
    """Encode AB|CD, AC|BD, AD|BC as 0, 1, 2 using the unique minimum sum."""
    a, b, c, d = quartets.T
    ab_cd = distances[a, b] + distances[c, d]
    ac_bd = distances[a, c] + distances[b, d]
    ad_bc = distances[a, d] + distances[b, c]
    split0 = (ab_cd < ac_bd) & (ac_bd == ad_bc)
    split1 = (ac_bd < ab_cd) & (ab_cd == ad_bc)
    split2 = (ad_bc < ab_cd) & (ab_cd == ac_bd)
    if not np.all(split0 | split1 | split2):
        raise ValueError(f"{context}: an unresolved or non-additive quartet was found")
    topology = np.zeros(len(quartets), dtype=np.uint8)
    topology[split1] = 1
    topology[split2] = 2
    return topology


def verify(args: argparse.Namespace, report: dict) -> None:
    target_text = args.tree.read_text(encoding="utf-8-sig").strip()
    target_graph, target_leaves = parse_newick(target_text, "output tree")
    taxa = sorted(target_leaves)
    if len(taxa) != EXPECTED_TAXA:
        raise ValueError(f"output tree: expected {EXPECTED_TAXA} taxa, got {len(taxa)}")
    quartets = np.array(list(combinations(range(EXPECTED_TAXA), 4)), dtype=np.intp)
    target_topology = quartet_topologies(
        leaf_distances(target_graph, target_leaves, taxa), quartets, "output tree"
    )

    count = 0
    gene_trees = 0
    expected_set = set(taxa)
    with args.genes.open(encoding="utf-8-sig") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            context = f"gene tree at line {line_number}"
            graph, leaves = parse_newick(line, context)
            observed_set = set(leaves)
            if observed_set != expected_set:
                missing = sorted(expected_set - observed_set)
                extra = sorted(observed_set - expected_set)
                raise ValueError(f"{context}: taxon mismatch; missing={missing}, extra={extra}")
            topology = quartet_topologies(leaf_distances(graph, leaves, taxa), quartets, context)
            count += int(np.count_nonzero(topology == target_topology))
            gene_trees += 1
    if gene_trees != EXPECTED_GENE_TREES:
        raise ValueError(f"expected {EXPECTED_GENE_TREES} gene trees, got {gene_trees}")

    denominator = gene_trees * len(quartets)
    report.update(
        count=count,
        denominator=denominator,
        normalized=count / denominator,
        taxoncheck={
            "passed": True,
            "taxa": len(taxa),
            "gene_trees": gene_trees,
            "all_taxon_sets_equal": True,
            "duplicate_leaf_names": False,
            "all_trees_binary": True,
        },
        result="verified" if count == args.expected_score else "score_mismatch",
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", type=Path, required=True, help="Final output Newick tree")
    parser.add_argument(
        "--genes", type=Path,
        default=Path(__file__).resolve().parents[2] / "example/genetree.nw",
        help="Input gene trees (the complete 48-taxon, 2,000-tree example)",
    )
    parser.add_argument("--expected-score", type=int, required=True, help="Integer score from the baseline log")
    parser.add_argument("--output", type=Path, help="Also save the JSON report to this path")
    args = parser.parse_args()
    started = perf_counter()
    report = {
        "method": "unit_edge_distances_four_point_condition",
        "tree_path": str(args.tree.resolve()),
        "gene_path": str(args.genes.resolve()),
        "expected_score": args.expected_score,
        "count": None,
        "denominator": None,
        "normalized": None,
        "taxoncheck": {"passed": False},
        "result": "verification_error",
        "verification_seconds": None,
        "included_in_baseline_timing": False,
    }
    try:
        verify(args, report)
    except (ValueError, OSError, RecursionError) as error:
        report["error"] = str(error)
    report["verification_seconds"] = round(perf_counter() - started, 6)
    encoded = json.dumps(report, indent=2, ensure_ascii=False)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(encoded + "\n", encoding="utf-8")
    print(encoded)
    return 0 if report["result"] == "verified" else 1


if __name__ == "__main__":
    sys.exit(main())
