"""Offline checks of the distributed inputs, report links, and results. Python 3.10+."""
import ast
import csv
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import sys
import tarfile
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parent
BENCH = ROOT / "benchmarks"
PAPER = BENCH / "paper_20261220"
SIM = BENCH / "simulation"
TAXA = re.compile(rb"[(,]\s*([A-Za-z0-9_]+)\s*(?=[:,)])")
HAN = re.compile(r"[\u2e80-\u312f\u31a0-\u31ff\u3400-\u9fff\uf900-\ufaff\U00020000-\U000323af]")
OLD_NAME = re.compile(r"ada[_]v3|aster2[-]main", re.I)


def check(ok, item):
    if not ok:
        raise ValueError(str(item))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def language(text, label):
    if not text.isascii():
        check(not HAN.search(text), f"Unexpected CJK text in {label}")
    check(not OLD_NAME.search(text), f"Legacy program name in {label}")


def verify_index():
    mapping = rows(ROOT / "REPORT_SOURCES.tsv")
    check([r["reference"] for r in mapping] == [f"S{i}" for i in range(1, 15)], "S1 to S14")
    for row in mapping:
        path = (ROOT / row["path"]).resolve()
        check(path.is_relative_to(ROOT) and path.is_file(), path)
        check(sha(path) == row["sha256"], path)
    for src in ["ASTER_PS", "aster2"]:
        for name in ["driver.cpp", "astral.hpp", "caster.hpp", "sister.hpp", "caster-dist.cpp"]:
            check((ROOT / src / "src" / name).is_file(), (src, name))
    for name in ["astral.hpp", "caster.hpp", "sister.hpp", "caster-dist.cpp"]:
        check(sha(ROOT / "ASTER_PS/src" / name) == sha(ROOT / "aster2/src" / name), name)
    print("PASS 14 report references and both sets of scoring sources")


def archive(path, count, expected):
    check(sha(path) == expected, path)
    genes = species = 0
    with tarfile.open(path, "r|gz") as tape:
        for member in tape:
            name = PurePosixPath(member.name)
            check(not name.is_absolute() and ".." not in name.parts, name)
            language(member.name, path)
            if member.isdir():
                continue
            check(member.isfile(), name)
            payload = tape.extractfile(member).read()
            if not payload.isascii():
                language(payload.decode("utf-8"), name)
            if name.name.startswith("g_trees"):
                genes += 1
            if name.name == "s_tree.trees":
                species += 1
    check((genes, species) == (count, 1), (path, genes, species))


def trees(file, count, names, checksum):
    check(sha(file) == checksum, file)
    got = 0
    with file.open("rb") as stream:
        for line in stream:
            if not line.strip():
                continue
            got += 1
            tips = TAXA.findall(line)
            check(len(tips) == len(names) and set(tips) == names, (file, got))
            check(line.rstrip().endswith(b";") and line.count(b";") == 1, (file, got))
            check(line.count(b"(") == line.count(b")"), (file, got))
    check(got == count, (file, got, count))


def groups(path, names, sizes):
    data = rows(path)
    check(len(data) == len(sizes), path)
    used = set()
    for item, shape in zip(data, sizes):
        parts = [item[k].encode().split(b",") for k in ("A", "B")]
        check(tuple(map(len, parts)) == shape, (path, shape))
        for part in parts:
            check(set(part) <= names and len(part) == len(set(part)) and used.isdisjoint(part), path)
            used.update(part)


def inputs():
    records = rows(SIM / "inputs/table1_verified.tsv")
    check({(int(r["n"]), int(r["Ne"])) for r in records} ==
          {(n, ne) for n in [200, 1000] for ne in [100000, 300000, 1000000]}, "SimPhy grid")
    check(len(records) == 6, "Six conditions")
    for r in records:
        loc = PAPER / "data" / r["name"]
        m = json.loads((loc / "manifest.json").read_text("utf-8"))
        n = int(r["n"])
        check(m["Ne"] == int(r["Ne"]) and m["n_taxa"] == n and m["n_gene_trees"] == 1000, loc)
        tips = {str(x).encode() for x in range(1, n + 1)}
        check(m["sha256"]["genetree.nw"] == r["input_sha"], loc)
        trees(loc / "species_tree.nw", 1, tips, m["sha256"]["species_tree.nw"])
        trees(loc / "genetree.nw", 1000, tips, r["input_sha"])
        archive(loc / m["raw_archive"], 1000, m["raw_archive_sha256"])
        for arm in ["true", "random"]:
            groups(PAPER / "groups" / f"s{n:04d}_{arm}.tsv", tips,
                   [(2, 2), (2, 3), (3, 4), (4, 4), (5, 6)])
    print("PASS 6 raw SimPhy archives, 6 paired species-tree files, 6,000 genes and 4 constraint sets")
    for folder in sorted((ROOT / "gene_trees").iterdir()):
        if not (folder / "manifest.json").is_file():
            continue
        meta = json.loads((folder / "manifest.json").read_text("utf-8"))
        tips = {str(k).encode() for k in meta["taxa"]}
        check(len(tips) == meta["n_taxa"] and meta["n_gene_trees"] == 2000, folder)
        trees(folder / "genetree.nw", 2000, tips, meta["sha256"])
        if folder.name == "sh_48_2000_v1":
            for design in ["random", "ref"]:
                groups(BENCH / "birds48_22_58_v1" / (design + ".tsv"), tips, [(2, 2), (5, 8)])
        else:
            trees(folder / "species_tree.nw", 1, tips, meta["truth_tree_sha256"])
            archive(folder / "simphy_raw.tar.gz", 2000, meta["raw_archive_sha256"])
        print("PASS", folder.name, len(tips), "taxa, 2,000 genes")


def results():
    insertion = rows(SIM / "insertion_only.tsv")
    check(len(insertion) == 18, "Table 3")
    check([sum(int(r[col + "_5000"]) for r in insertion) for col in
           ["splits_added", "hits_added", "macro_added", "macro_hits_added"]] == [727, 78, 99, 3], "Table 3 totals")
    for r in insertion:
        folder = SIM / "runs" / r["dataset"] / r["arm"]
        check(all((folder / (s + ".tsv")).is_file() for s in ["D"] + [f"T{i}" for i in range(8)]), folder)
    pairs = rows(SIM / "sim_spr_pairs.tsv")
    check(len(pairs) == 3 and all(x["single_F"] == x["combo_F"] for x in pairs), "Table 4")
    for r in pairs:
        dp = SIM / "frozen" / r["dataset"] / r["arm"] / "dp9.nw"
        check(sha(dp) == r["dp_sha256"], dp)
    serial = rows(SIM / "serial5000/summary.tsv")
    check(len(serial) == 4 and all((SIM / r["tree"]).is_file() for r in serial), "Table 5")
    check({r["arm"]: int(r["F"]) for r in serial} ==
          dict(original=27975673480, free=27975673480, true=27975634520, random=27686907956), "Table 5 scores")
    exact = BENCH / "birds48_minimum_splits_exact_v1"
    observed = {r["tree"]: int(r["F"]) for r in rows(exact / "results.tsv")}
    check(observed["best"] == 215899959 and observed["ASTER-PS"] == 224708515, "Figure 2")
    check(sha(exact / "58/random.tsv") == sha(BENCH / "birds48_22_58_v1/random.tsv"), "Avian constraints")
    print("PASS candidate pools, paired runs, final scores and minimum-replacement records")


def inventory():
    records = (ROOT / "SHA256SUMS").read_text("ascii").splitlines()
    for row in records:
        expected, name = row.split("  ", 1)
        p = (ROOT / name).resolve()
        check(p.is_relative_to(ROOT) and sha(p) == expected, name)
        language(name, name)
        if p.suffix in {".gz", ".png", ".npy"}:
            continue
        text = p.read_text("utf-8-sig")
        language(text, name)
        if p.suffix == ".json":
            language(json.dumps(json.loads(text), ensure_ascii=False), name)
        if p.suffix == ".py":
            ast.parse(text, filename=name)
        if p.suffix in {".svg", ".vcxproj", ".filters", ".slnx", ".user"}:
            ElementTree.fromstring(text)
        if p.suffix == ".md":
            for ref in re.findall(r"\]\(([^)\n]+)\)", text):
                if ref.startswith(("http:", "https:", "#")):
                    continue
                dest = (p.parent / ref.split("#")[0]).resolve()
                check(dest.is_relative_to(ROOT) and dest.exists(), (name, ref))
    print("PASS", len(records), "file hashes, English text, source syntax and local documentation links")


if __name__ == "__main__":
    if sys.version_info < (3, 10):
        raise SystemExit("Use Python 3.10 or later.")
    verify_index()
    results()
    inputs()
    inventory()
