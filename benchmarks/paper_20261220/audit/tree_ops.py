"""Project Newick parser, split counts and an exact restricted-DP check."""
from __future__ import annotations

import re
from collections import defaultdict

# From quartet_io.py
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



# From topology.py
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


def threshold(splits: frozenset[int], n: int, pct: int) -> frozenset[int]:
    """Require at least pct percent of the taxa on both sides of each edge."""
    if not pct:
        return splits
    size = (n * pct + 99) // 100
    return frozenset(x for x in splits if size <= x.bit_count() <= n - size)



# From verify_dp.py
PLAIN = re.compile(r"[(),;]|[^(),;\s]+")


def vertices(text, bits):
    """Parse the plain binary Newick in candidate records, preserving preorder.

    Internal node numbers are assigned at opening parentheses. Index zero is
    the degree-two display root. It is excluded from the returned records.
    """
    full = (1 << len(bits)) - 1
    stack, out = [], []
    index, current, done = 0, 0, False
    for token in PLAIN.findall(text):
        if done:
            raise ValueError("trailing Newick tokens")
        if token == "(":
            if current:
                raise ValueError("unexpected '('")
            stack.append((index, 0))
            index += 1
        elif token == ",":
            if not current or not stack or stack[-1][1]:
                raise ValueError("missing or extra child")
            stack[-1] = (stack[-1][0], current)
            current = 0
        elif token == ")":
            if not stack or not current or not stack[-1][1]:
                raise ValueError("expected two children")
            position, left = stack.pop()
            right = current
            if left & right:
                raise ValueError("duplicate taxon")
            current = left | right
            if position:
                out.append((position, tuple(sorted((left, right, full ^ current)))))
        elif token == ";":
            if stack or current != full:
                raise ValueError("unclosed Newick or missing species")
            done = True
        else:
            if current or token not in bits:
                raise ValueError(f"unexpected leaf or annotation: {token}")
            current = bits[token]
    if not done or len(out) != len(bits)-2 or len({t for _, t in out}) != len(out):
        raise ValueError("invalid number of real tripartitions")
    return out


def optimum(weights, n):
    """Root the unrooted DP at the first species. Each vertex has one orientation."""
    choices = defaultdict(list)
    for tri, score in weights.items():
        x, y = (s for s in tri if not s & 1)
        choices[x | y].append((x, y, score))
    scores = {1 << i: 0 for i in range(n)}
    for parent in sorted(choices, key=int.bit_count):
        scores[parent] = max(scores[x] + scores[y] + score for x, y, score in choices[parent])
    return scores[(1 << n) - 2]


