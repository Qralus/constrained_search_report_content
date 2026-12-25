"""Byte-level preservation check and review patch; never changes source files.

Only four existing search/driver files may differ. The integrated profile adds
the SPR-DP plugin and the trace header. Scoring backends, placement scoring,
utilities and restricted DP must match exactly. External plugins are inventoried
separately and are copied alongside src when applying a patch.
Run again after every source edit; an older receipt is not a current guarantee.
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import difflib
import hashlib
import json
from pathlib import Path
import sys

ALLOWED_WIRING = frozenset({
    "src/driver.cpp", "src/optimization_algorithm.hpp", "src/nni_algorithm.hpp",
    "src/spr44.hpp",
})
INTEGRATED_HEADERS = frozenset({
    "src/v3_trace.hpp", "src/spr_dp/plugin.hpp", "src/spr_dp/scoring.hpp",
    "src/spr_dp/selection.hpp", "src/spr_dp/topology.hpp",
})
CORE_PLUGIN = frozenset("constrained_search/" + name + ".hpp" for name in
                        ("adapter", "cli", "constraints", "placement_plugin", "search_hooks"))
EXTRA_PLUGIN = frozenset({"constrained_search/spr_mask.hpp"}) | frozenset(
    "divide/" + name + ".hpp" for name in ("plugin", "plan", "nj", "affinity", "sites", "join"))


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def inventory(root: Path) -> dict[str, Path]:
    source = root / "src"
    if not source.is_dir():
        raise ValueError(f"Source directory missing: {source}")
    return {path.relative_to(root).as_posix(): path for path in source.rglob("*") if path.is_file()}


def review_diff(name: str, before: bytes | None, after: bytes | None) -> str:
    # splitlines(keepends=True) preserves CRLF and final-newline differences.
    # A missing newline needs an explicit patch marker, not concatenated +/- lines.
    old_lines = (before or b"").decode("utf-8").splitlines(keepends=True)
    new_lines = (after or b"").decode("utf-8").splitlines(keepends=True)
    output = []
    for line in difflib.unified_diff(
        old_lines, new_lines,
        fromfile=f"a/{name}" if before is not None else "/dev/null",
        tofile=f"b/{name}" if after is not None else "/dev/null",
    ):
        output.append(line)
        if not line.endswith("\n"):
            output.append("\n\\ No newline at end of file\n")
    return "".join(output)


def inspect(upstream: Path, project: Path, constraints_only: bool = False) -> tuple[dict, str]:
    original, modified = inventory(upstream), inventory(project)
    added = frozenset() if constraints_only else INTEGRATED_HEADERS
    records, patches = [], []
    for name in sorted(original.keys() | modified.keys() | added):
        old = original[name].read_bytes() if name in original else None
        new = modified[name].read_bytes() if name in modified else None
        if name in added:
            status = ("unexpected_upstream_file" if old is not None else
                      "new_plugin_header" if new else "missing_plugin_header")
        elif old is None:
            status = "unexpected_src_file"
        elif new is None:
            status = "missing_upstream_file"
        elif old == new:
            status = "byte_identical"
        elif name in ALLOWED_WIRING:
            status = "allowed_wiring_modified"
        else:
            status = "forbidden_modified"
        record = {
            "path": name, "status": status, "wiring_allowlisted": name in ALLOWED_WIRING,
            "upstream_sha256": None if old is None else digest(old),
            "project_sha256": None if new is None else digest(new),
            "upstream_bytes": None if old is None else len(old),
            "project_bytes": None if new is None else len(new),
        }
        if old != new:
            try:
                patches.append(review_diff(name, old, new))
            except UnicodeDecodeError:
                record["patch_note"] = "Non-UTF-8 file: SHA-256 comparison is authoritative; text patch omitted."
        records.append(record)
    counts = dict(Counter(record["status"] for record in records))
    violations = [record["path"] for record in records if record["status"] not in
                  ("byte_identical", "allowed_wiring_modified", "new_plugin_header")]
    protected = [record for record in records if record["path"] in original
                 and not record["wiring_allowlisted"]]
    required = CORE_PLUGIN if constraints_only else CORE_PLUGIN | EXTRA_PLUGIN
    observed = {p.relative_to(project).as_posix() for directory in ("constrained_search", "divide")
                for p in (project / directory).rglob("*.hpp")}
    plugins = []
    for name in sorted(required | observed):
        data = (project / name).read_bytes() if name in observed else None
        if name in required and not data:
            violations.append(name)
        plugins.append({"path": name, "required": name in required,
                        "bytes": len(data) if data is not None else None,
                        "sha256": digest(data) if data is not None else None})
    for name in ALLOWED_WIRING:
        if name not in original or name not in modified or original[name].read_bytes() == modified[name].read_bytes():
            if name not in violations:
                violations.append(name)
    manifest = "".join(f"{r['path']}\t{r['project_sha256']}\n" for r in records)
    result = {
        "schema_version": 2,
        "profile": "constraints-only" if constraints_only else "ASTER-PS",
        "checked_at_utc": datetime.now(timezone.utc).isoformat(),
        "status": "passed" if not violations else "failed",
        "upstream_root": str(upstream), "project_root": str(project),
        "scope": "Every regular file under src, including line endings. Plugin header hashes are recorded separately.",
        "allowed_wiring_files": sorted(ALLOWED_WIRING),
        "required_new_src_headers": sorted(added),
        "external_headers": plugins,
        "allowlist_note": "Inspect the patch for semantic changes. Only named additions are allowed. No upstream file may be deleted.",
        "upstream_file_count": len(original), "project_file_count": len(modified),
        "counts": counts, "violations": violations,
        "protected_files_byte_identical": all(r["status"] == "byte_identical" for r in protected),
        "protected_file_count": len(protected),
        "project_src_manifest_sha256": digest(manifest.encode("utf-8")),
        "files": records,
    }
    return result, "".join(patches)


def main() -> int:
    project_default = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=project_default)
    parser.add_argument("--constraints-only", action="store_true",
                        help="Audit a copy with only the four constraint hooks applied")
    parser.add_argument("--upstream", type=Path, default=project_default.parent / "aster2")
    parser.add_argument("--output", type=Path, help="Default: PROJECT/provenance/upstream_verification.json")
    parser.add_argument("--patch", type=Path, help="Default: PROJECT/provenance/upstream_wiring.patch")
    args = parser.parse_args()
    project, upstream = args.project.resolve(), args.upstream.resolve()
    stem = "constraints_only" if args.constraints_only else "upstream"
    output = (args.output or project / "provenance" / (stem + "_verification.json")).resolve()
    patch_name = "constraints_only.patch" if args.constraints_only else "upstream_wiring.patch"
    patch_path = (args.patch or project / "provenance" / patch_name).resolve()
    # Explicitly forbid placing generated artifacts anywhere in either source tree.
    for destination in (output, patch_path):
        if any(destination.is_relative_to(project / d) for d in ("src", "divide", "constrained_search")):
            parser.error("Report/patch output cannot be inside a source directory.")
        if destination.is_relative_to(upstream):
            parser.error("The upstream directory is read-only for this tool.")
    if output == patch_path:
        parser.error("Report and patch must have different paths.")
    result, patch = inspect(upstream, project, args.constraints_only)
    output.parent.mkdir(parents=True, exist_ok=True)
    patch_path.parent.mkdir(parents=True, exist_ok=True)
    patch_bytes = patch.encode("utf-8")
    if result["status"] == "passed":
        patch_path.write_bytes(patch_bytes)
        result["patch_path"] = str(patch_path)
        result["patch_sha256"] = digest(patch_bytes)
        standalone = project / "provenance/constraints_only.patch"
        if not args.constraints_only and standalone.is_file():
            result["constraints_only_patch_sha256"] = digest(standalone.read_bytes())
    result["verification_tool_sha256"] = digest(Path(__file__).read_bytes())
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": result["status"], "counts": result["counts"],
                      "violations": result["violations"], "report": str(output),
                      "patch": str(patch_path)}, ensure_ascii=False))
    return 0 if result["status"] == "passed" else 1


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    raise SystemExit(main())
