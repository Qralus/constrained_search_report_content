"""Split extraction from benchmarks/macro_8plus_20261219/topology.py."""
from quartet_io import parse_newick

def unrooted(text: str, bits: dict[str, int], source: str) -> frozenset[int]:
    """All n-3 nontrivial splits, canonicalized by the smaller integer bit mask."""
    graph, names = parse_newick(text, source)
    if names.keys() != bits.keys():
        raise ValueError(f"{source}: missing {bits.keys()-names.keys()}, extra {names.keys()-bits.keys()}")
    n = len(bits)
    all_mask = (1 << n) - 1
    parent = [-1] * len(graph)
    order = [0]
    for i in order:
        for j in graph[i]:
            if j != parent[i]:
                parent[j] = i
                order.append(j)
    values = [0] * len(graph)
    for label, leaf in names.items():
        values[leaf] = bits[label]
    out = set()
    for v in reversed(order[1:]):
        side = values[v]
        values[parent[v]] |= side
        if 1 < side.bit_count() < n - 1:
            # The artificial binary root has two arcs for the same unrooted split.
            out.add(min(side, all_mask ^ side))
    if values[0] != all_mask or len(out) != n - 3:
        raise ValueError(f"{source}: expected {n-3} unique internal edges, got {len(out)}")
    return frozenset(out)
