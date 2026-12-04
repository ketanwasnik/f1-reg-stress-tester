"""Export resolved rulebook versions to JSON, for consumers outside this package.

Each output file is one fully composed version (base chain plus overlays,
exactly as load_rulebook returns it), with a header that pins where it came
from: the repository commit, the SHA-256 of every YAML layer in its base chain,
and the issues cited. Values and article numbers only; no clause text (the
YAML holds none).

The export refuses to run when any layer in a requested chain differs from the
committed file, so the commit in the header always describes the values.

Usage (from the repository root):
    uv run python scripts/export_rulebook.py --out <dir> [r26 r27 ...]

Output: <dir>/<stem>.json, UTF-8, LF, keys sorted, 2-space indent, trailing
newline. The same commit always gives byte-identical files.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

from stresstest.rulebook.loader import _VERSIONS_DIR, _layer_chain, load_rulebook

FORMAT_VERSION = 1
DEFAULT_VERSIONS = ("r26", "r27")


def _git(args: list[str], cwd: Path) -> str:
    return subprocess.run(
        ["git", *args], cwd=cwd, check=True, capture_output=True, text=True
    ).stdout.strip()


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def export_version(stem: str, versions_dir: Path, repo_root: Path, commit: str) -> dict:
    chain = [layer["__stem__"] for layer in _layer_chain(stem, versions_dir)]
    files = {s: versions_dir / f"{s}.yaml" for s in chain}

    dirty = _git(
        ["status", "--porcelain", "--", *[str(p.relative_to(repo_root)) for p in files.values()]],
        repo_root,
    )
    if dirty:
        raise SystemExit(
            f"export_rulebook: uncommitted changes in the {stem} chain; commit first:\n{dirty}"
        )

    rb = load_rulebook(stem, versions_dir)
    values = {}
    for article in sorted(rb.values):
        tv = rb.values[article]
        entry = tv.model_dump(mode="json")
        entry["layer"] = rb.provenance[article]
        values[article] = entry

    return {
        "format_version": FORMAT_VERSION,
        "version": rb.name,
        "stem": stem,
        "base_chain": chain,
        "source_repo": "f1-reg-stress-tester",
        "source_commit": commit,
        "source_files": {
            s: {"path": str(p.relative_to(repo_root)), "sha256": _sha256(p)}
            for s, p in files.items()
        },
        "issues": sorted({v["issue"] for v in values.values()}),
        "n_articles": len(values),
        "values": values,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("versions", nargs="*", default=list(DEFAULT_VERSIONS))
    ap.add_argument("--out", required=True, type=Path, help="output directory")
    args = ap.parse_args(argv)

    versions_dir = _VERSIONS_DIR
    repo_root = Path(_git(["rev-parse", "--show-toplevel"], versions_dir))
    commit = _git(["rev-parse", "HEAD"], repo_root)

    args.out.mkdir(parents=True, exist_ok=True)
    for stem in args.versions:
        doc = export_version(stem, versions_dir, repo_root, commit)
        text = json.dumps(doc, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
        path = args.out / f"{stem}.json"
        path.write_bytes(text.encode("utf-8"))
        print(
            f"{stem}: {doc['n_articles']} articles, chain {'->'.join(doc['base_chain'])}, "
            f"commit {commit[:7]}, sha256 {hashlib.sha256(text.encode('utf-8')).hexdigest()[:16]}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
