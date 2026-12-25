"""Stable topology IDs, extracted from the ASTER2 baseline runner."""
import hashlib
import json
import re

def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def stable_json(value) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def parse_newick(text: str):
    """Topology parser; supports quoted labels and discards annotations/lengths."""
    tokens = re.findall(r"'(?:[^']|'')*'|\[[^\]]*\]|[(),:;]|[^\s(),:;\[\]]+", text)
    tokens = [t for t in tokens if not t.startswith("[")]
    index = 0

    def parse():
        nonlocal index
        if tokens[index] == "(":
            index += 1
            children = [parse()]
            while tokens[index] == ",":
                index += 1
                children.append(parse())
            if tokens[index] != ")":
                raise ValueError("Invalid Newick parentheses")
            index += 1
            if index < len(tokens) and tokens[index] not in (",", ")", ":", ";"):
                index += 1
            node = tuple(children)
        else:
            label = tokens[index]
            index += 1
            node = label[1:-1].replace("''", "'") if label.startswith("'") else label
        if index < len(tokens) and tokens[index] == ":":
            index += 2
        return node

    node = parse()
    if index != len(tokens) - 1 or tokens[index] != ";":
        raise ValueError("Expected exactly one semicolon-terminated Newick tree")
    return node


def leaf_names(node):
    if isinstance(node, str):
        return [node]
    return [name for child in node for name in leaf_names(child)]


def topology_record(text: str):
    node = parse_newick(text)
    leaves = leaf_names(node)
    if len(leaves) != len(set(leaves)):
        raise ValueError("Duplicate taxon in output tree")
    names = sorted(leaves)
    ids = {name: i for i, name in enumerate(names)}
    full = (1 << len(names)) - 1
    splits = set()

    def walk(cur):
        if isinstance(cur, str):
            return 1 << ids[cur]
        mask = 0
        for child in cur:
            mask |= walk(child)
        count = mask.bit_count()
        if 1 < count < len(names) - 1:
            splits.add(min(mask, full ^ mask))
        return mask

    walk(node)
    record = {"taxa": names, "nontrivial_splits_hex": [format(s, "x") for s in sorted(splits)]}
    record["sha256"] = digest(stable_json(record).encode("utf-8"))
    record["tree_id"] = "T-" + record["sha256"][:16]
    return record


