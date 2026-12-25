"""Newick parser excerpted from isolation_group_screening/tools/quartet_io.py."""
import re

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
