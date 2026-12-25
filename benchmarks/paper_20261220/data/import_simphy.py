"""Convert one single-copy SimPhy replicate into a truth tree and an ASTRAL input."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'audit'))
from tree_ops import TOKEN, parse_newick
from topology_record import topology_record


def one_tree(path):
    rows = [s.strip() for s in path.read_text(encoding="utf-8-sig").splitlines() if s.strip()]
    if len(rows) != 1:
        raise ValueError(f"{path}: expected one Newick tree on one line, found {len(rows)} lines")
    return rows[0]


def species_labels(text, species, name):
    _, leaves = parse_newick(text, name)
    mapping = {}
    for leaf in leaves:
        parts = leaf.rsplit("_", 2)
        if len(parts) != 3 or not all(x.isdecimal() for x in parts[1:]) or parts[0] not in species:
            raise ValueError(f"{name}: unexpected SimPhy gene leaf {leaf!r}")
        mapping[leaf] = parts[0]
    if len(mapping) != len(species) or set(mapping.values()) != species:
        raise ValueError(f"{name}: expected exactly one gene leaf per species")

    # A leaf label follows '(' or ','. Keeping the other tokens verbatim also
    # preserves internal labels or comments that happen to contain a gene ID.
    previous = ""
    pieces = []
    for match in TOKEN.finditer(text):
        token = match.group()
        if token.isspace() or token.startswith("["):
            pieces.append(token)
            continue
        replacement = token
        if previous in ("(", ",") and token != "(":
            if token.startswith("'"):
                key = token[1:-1].replace("''", "'")
                replacement = "'" + mapping[key].replace("'", "''") + "'"
            else:
                replacement = mapping[token]
        pieces.append(replacement)
        previous = token
    return "".join(pieces)


def import_replicate(source, dest, n_taxa, n_loci):
    if dest.exists():
        raise FileExistsError(f"Use a new output directory: {dest}")
    if n_taxa < 4 or n_loci < 1:
        raise ValueError("Specify at least four species and one locus")
    species_path = source / "s_tree.trees"
    truth = one_tree(species_path)
    _, leaves = parse_newick(truth, str(species_path))
    species = set(leaves)
    if len(species) != n_taxa:
        raise ValueError(f"Expected {n_taxa} species, found {len(species)}")
    truth_topology = topology_record(truth)
    truth_splits = set(truth_topology["nontrivial_splits_hex"])
    if len(truth_splits) != n_taxa - 3:
        raise ValueError("Species tree is not fully resolved as an unrooted tree")

    loci = {}
    for path in source.glob("g_trees*.trees"):
        label = re.fullmatch(r"g_trees([0-9]+)\.trees", path.name)
        if not label or int(label[1]) in loci:
            raise ValueError(f"Invalid or duplicated locus number in {path.name}")
        loci[int(label[1])] = path
    if set(loci) != set(range(1, n_loci + 1)):
        raise ValueError(f"Expected consecutive locus files 1..{n_loci}, found {len(loci)}")

    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as scratch:
        stage = Path(scratch) / "converted"
        stage.mkdir()
        (stage / "species_tree.nw").write_bytes((truth + "\n").encode("utf-8"))
        distances = []
        distinct = set()
        with (stage / "genetree.nw").open("wb") as out:
            for number in sorted(loci):
                path = loci[number]
                tree = species_labels(one_tree(path), species, path.name)
                topology = topology_record(tree)
                splits = frozenset(topology["nontrivial_splits_hex"])
                if set(topology["taxa"]) != species or len(splits) != n_taxa - 3:
                    raise ValueError(f"{path}: unexpected leaf set or unresolved topology")
                distances.append(len(truth_splits ^ splits))
                distinct.add(splits)
                out.write((tree + "\n").encode("utf-8"))
        mean = sum(distances) / n_loci
        proof = dict(n_taxa=n_taxa, n_gene_trees=n_loci, all_trees_binary=True,
                     one_gene_per_species_per_locus=True, same_taxon_set_every_gene=True,
                     unrooted_rf_definition="Number of nontrivial splits present in exactly one of the two trees",
                     unrooted_rf_maximum_possible=2*(n_taxa-3), unrooted_rf_mean=mean,
                     unrooted_rf_min=min(distances), unrooted_rf_max=max(distances),
                     normalized_unrooted_rf_mean=mean/(2*(n_taxa-3)),
                     identical_to_truth_unrooted=distances.count(0),
                     distinct_unrooted_gene_topologies=len(distinct), truth_tree_id=truth_topology["tree_id"],
                     sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                             for p in [stage / "species_tree.nw", stage / "genetree.nw"]})
        (stage / "verification.json").write_text(json.dumps(proof, indent=2) + "\n", encoding="utf-8")
        stage.rename(dest)
    return proof


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("simphy_replicate", type=Path)
    parser.add_argument("new_output_directory", type=Path)
    parser.add_argument("--taxa", type=int, required=True)
    parser.add_argument("--loci", type=int, required=True)
    args = parser.parse_args()
    print(json.dumps(import_replicate(args.simphy_replicate, args.new_output_directory,
                                     args.taxa, args.loci), indent=2))
