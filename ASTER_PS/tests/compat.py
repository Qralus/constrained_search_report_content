"""Sequential smoke checks for all bundled scoring backends.

Build all targets and --extra tests/move_test.cpp with build.py first.
Usage: python -B tests/compat.py OUTDIR (a new directory).
"""
import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import random
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from build import checked_exe, clean_env, TARGETS

TAXA = list("abcdef")
GROUPS = [(set("ab"), set("cd")), (set("ab"), set("ef"))]
SEED = 76203409


def check(valid, message):
    if not valid:
        raise ValueError(message)


def fixtures(d):
    d.mkdir()
    (d / "groups.tsv").write_text("id\tA\tB\nG1\ta,b\tc,d\nG2\ta,b\te,f\n")
    major = "(((a:0.1,c:0.1)95:0.3,(b:0.1,d:0.1)90:0.3)85:0.2,(e:0.1,f:0.1)92:0.3);\n"
    minor = "(((a:0.1,b:0.1)95:0.3,(c:0.1,d:0.1)90:0.3)85:0.2,(e:0.1,f:0.1)92:0.3);\n"
    (d / "genes.nw").write_text(major * 12 + minor * 3)
    names = TAXA + ["sp" + str(i) for i in range(30)]
    fasta, states = [], []
    for taxon in TAXA:
        sequence, types = "", []
        for pair in (["ac", "bd", "ef"],) * 12 + (["ab", "cd", "ef"],) * 3:
            g = next(i for i, group in enumerate(pair) if taxon in group)
            sequence += "".join(b[g] for b in ("ACG", "GTA", "CAT", "TGC"))
            types.extend([0 if g == 0 else 1, g, 2 if g == 0 else 0])
        fasta.append(f">{taxon}\n{sequence}\n")
        states.append(taxon + " " + " ".join(map(str, types)) + "\n")
    (d / "6.fasta").write_text("".join(fasta))
    (d / "6.txt").write_text("6 45\n" + "".join(states))
    r = random.Random(SEED)
    (d / "36.fasta").write_text("".join(
        f">{x}\n" + "".join(r.choices("ACGT", k=96)) + "\n" for x in names))
    r = random.Random(SEED)
    (d / "36.txt").write_text("36 40\n" + "".join(
        x + " " + " ".join(r.choices("012", k=40)) + "\n" for x in names))
    return names


def validate_tree(text, expected, constrained):
    """Enumerate real edge splits from plain Newick with no branch annotations."""
    tokens = iter(re.findall(r"[\w]+|[(),;]", text))
    leaves, parts = [], []

    def parse():
        first = next(tokens)
        if first == "(":
            a = parse()
            check(next(tokens) == ",", "binary node expected")
            b = parse()
            check(next(tokens) == ")", "unclosed node")
            part = a | b
        else:
            leaves.append(first)
            part = frozenset([first])
        parts.append(part)
        return part

    whole = parse()
    check(next(tokens) == ";" and not list(tokens), "malformed Newick")
    check(len(leaves) == len(expected) and whole == frozenset(expected), "wrong leaf set")
    if constrained:
        for a, b in GROUPS:
            check(any((a <= p and b.isdisjoint(p)) or (b <= p and a.isdisjoint(p)) for p in parts),
                  f"no separating edge for {a} | {b}")
    return {frozenset((p, whole - p)) for p in parts if 1 < len(p) < len(whole) - 1}


def validate_trace(d, expected, constrained, scale):
    with (d / "trace.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    output = validate_tree((d / "stdout.txt").read_text(), expected, constrained)
    for row in rows:
        tree = validate_tree(row["tree"], expected, constrained)
        check(math.isfinite(float(row["score"])), "nonfinite score")
    check(rows[-1]["stage"] == "final" and output == tree, "output differs from trace")
    batches = int(rows[-1]["batch"])
    check(batches >= 2, "incomplete search")
    for i in range(1, batches + 1):
        steps = [row["stage"] for row in rows if int(row["batch"]) == i]
        check(steps.count("ordinary") == 8 and steps.count("divide") == 1 and
              steps.count("candidate_nni") == 9 and steps.count("pool_dp") == 1 and
              1 <= steps.count("spr") == steps.count("nni") <= 6, "wrong batch structure")
    spr = [row for row in rows if row["stage"] == "spr"]
    for row in spr:
        actual = float(row["score"]) - float(row["before"])
        predicted = scale * float(row["planned_local"])
        check(math.isclose(actual, predicted, rel_tol=1e-8, abs_tol=0.001), f"gain mismatch {row}")
    return [batches, len(rows), len(spr), sum(int(row["selected"]) for row in spr), rows[-1]["score"]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    out = parser.parse_args().out.resolve()
    # Validate every static program and its receipt before spawning any process.
    tools = {name: checked_exe(name) for name in (*TARGETS, "move_test")}
    out.mkdir(parents=True, exist_ok=False)
    data = out / "input"
    names = fixtures(data)
    env = clean_env()
    meta = {"seed": SEED, "path": env["PATH"], "sha256": {
        n: sha256(p.read_bytes()).hexdigest() for n, p in tools.items()}}
    (out / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")

    def run(name, tool, *args):
        d = out / name
        d.mkdir()
        command = list(map(str, [tools[tool], *args]))
        (d / "command.json").write_text(json.dumps(command, indent=2) + "\n")
        p = subprocess.run(command, cwd=d, env=env, timeout=180, capture_output=True)
        (d / "stdout.txt").write_bytes(p.stdout)
        (d / "stderr.txt").write_bytes(p.stderr)
        check(not p.returncode, f"{name} exited {p.returncode}, see {d}")
        return d

    moves = run("move_test", "move_test")
    check((moves / "stdout.txt").read_text().startswith("PASS"), "move oracle")
    matrix = run("matrix", "caster-dist", "-i", data / "6.fasta", "--no-log", "--chunk", 10000)
    lines = [line.split() for line in (matrix / "stdout.txt").read_text().splitlines() if line.strip()]
    check(lines[0] == ["6"] and sorted(r[0] for r in lines[1:]) == TAXA, "wrong matrix rows")
    mat = [[float(v) for v in r[1:]] for r in lines[1:]]
    check(all(len(r) == 6 and r[i] == 0 and all(math.isfinite(v) and math.isclose(v, mat[j][i])
              for j, v in enumerate(r)) for i, r in enumerate(mat)), "invalid matrix")
    cases = [("astral", 6, "genes.nw", m) for m in range(1, 5)]
    cases += [(t, n, f"{n}.{suffix}", None) for t, suffix in
              [("caster", "fasta"), ("sister", "txt")] for n in (6, 36)]
    with (out / "summary.tsv").open("w", newline="") as stream:
        write = csv.writer(stream, delimiter="\t", lineterminator="\n").writerow
        write(["case", "taxa", "constraints", "batches", "trees_checked", "spr_rounds",
               "moves_selected", "score", "status"])
        for tool, n, source, mode in cases:
            for constrained in (False, True):
                tag = f"{tool}{mode or ''}_{n}_{'groups' if constrained else 'free'}"
                args = ["--mode", mode] if mode else []
                if constrained:
                    args += ["--constraints", data / "groups.tsv"]
                d = run(tag, tool, "-i", data / source, "-u", "none", "-l", "none", "-t", 1,
                        "--no-log", "--v3-log", "trace.tsv", *args)
                metrics = validate_trace(d, names[:n], constrained, 1 if mode else 4)
                write([tag, n, 2 if constrained else 0, *metrics, "PASS"])
                print(tag, *metrics, "PASS", flush=True)


if __name__ == "__main__":
    main()
