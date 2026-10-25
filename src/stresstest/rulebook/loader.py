"""Load and compose a rulebook version from YAML (handover D6).

Composition model
-----------------
R26 is the full base. R27, R26-pre and R28, and the ambiguity variants
(A1/A2/A5), are *delta overlays*: each file lists only the articles that differ
from its base, under a `base:` pointer. The loader walks the base chain and
applies overlays in order, so the R27 file literally *is* the 2026->2027 change
list — which is what the forecast's per-rule attribution needs (D-D), and what
keeps copy-paste drift out of the versions.

An overlay entry replaces the whole article entry (one article = one value
object). Provenance records which file each resolved article came from, so a
test can assert the overlay touched only the articles it meant to.

File format (YAML)
------------------
    version: R27
    base: r26          # optional; omit for a root base like R26
    values:
      C5.2.7:
        value: 375.0
        unit: kW
        article: C5.2.7
        issue: "2027 C Iss04"
        tag: REG

Every value is validated through TaggedValue on load, so a missing field or an
unknown tag raises here rather than entering the model (Rule 23).
"""

from __future__ import annotations

from pathlib import Path

import yaml
from pydantic import ValidationError

from stresstest.rulebook.models import Rulebook, TaggedValue

_VERSIONS_DIR = Path(__file__).parent / "versions"


class RulebookError(Exception):
    """Raised when a rulebook file is malformed, missing, or self-contradictory."""


def _version_path(stem: str, versions_dir: Path) -> Path:
    path = versions_dir / f"{stem}.yaml"
    if not path.exists():
        raise RulebookError(f"rulebook file not found: {path}")
    return path


def _read_layer(stem: str, versions_dir: Path) -> dict:
    path = _version_path(stem, versions_dir)
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except yaml.YAMLError as exc:  # pragma: no cover - passthrough
        raise RulebookError(f"{path}: invalid YAML: {exc}") from exc
    if not isinstance(raw, dict):
        raise RulebookError(f"{path}: top level must be a mapping")
    if "values" not in raw or not isinstance(raw["values"], dict):
        raise RulebookError(f"{path}: missing or non-mapping 'values' block")
    return raw


def _layer_chain(stem: str, versions_dir: Path) -> list[dict]:
    """Return [root_base, ..., requested] following each file's `base:` pointer.

    Detects cycles. The returned list is base-first so overlays apply in order.
    """
    chain: list[dict] = []
    seen: list[str] = []
    current: str | None = stem
    while current is not None:
        if current in seen:
            cycle = " -> ".join([*seen, current])
            raise RulebookError(f"cyclic base chain: {cycle}")
        seen.append(current)
        layer = _read_layer(current, versions_dir)
        layer["__stem__"] = current
        chain.append(layer)
        current = layer.get("base")
    chain.reverse()  # base-first
    return chain


def _validate_entry(article: str, entry: object, stem: str) -> TaggedValue:
    if not isinstance(entry, dict):
        raise RulebookError(
            f"{stem}.yaml: article '{article}' must map to a value object, "
            f"got {type(entry).__name__}"
        )
    try:
        tv = TaggedValue(**entry)
    except ValidationError as exc:
        raise RulebookError(
            f"{stem}.yaml: article '{article}' failed validation "
            f"(missing field, bad tag, or extra key):\n{exc}"
        ) from exc
    if tv.article != article:
        raise RulebookError(
            f"{stem}.yaml: article key '{article}' does not match the value's "
            f"own article field '{tv.article}'"
        )
    return tv


def load_rulebook(version: str, versions_dir: Path | None = None) -> Rulebook:
    """Load `version`, composing its base chain and overlays.

    Parameters
    ----------
    version      file stem to load, e.g. 'r26', 'r27'.
    versions_dir directory of YAML files; defaults to the package versions dir.

    Returns a fully-composed, validated Rulebook. Raises RulebookError on any
    malformed file, missing base, cycle, or invalid value.
    """
    versions_dir = versions_dir or _VERSIONS_DIR
    chain = _layer_chain(version, versions_dir)

    values: dict[str, TaggedValue] = {}
    provenance: dict[str, str] = {}
    name: str | None = None

    for layer in chain:
        stem = layer["__stem__"]
        name = layer.get("version", name)
        for article, entry in layer["values"].items():
            values[article] = _validate_entry(article, entry, stem)
            provenance[article] = stem

    if name is None:
        name = version

    return Rulebook(name=name, values=values, provenance=provenance)
