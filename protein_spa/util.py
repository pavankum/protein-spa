"""Small helpers shared by preparation (protein_spa) and review (protein_spa.viz)."""

from __future__ import annotations

import hashlib
import json
import os
import re
from datetime import datetime, timezone
from pathlib import Path


def write_json(path, data) -> None:
    """Write JSON atomically (temporary file, then rename), creating the folder if needed."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, default=str), encoding="utf-8")
    os.replace(str(tmp), str(path))


def now_iso() -> str:
    return datetime.now(timezone.utc).isoformat()


def sanitize_name(value: str) -> str:
    """A file-name-safe version of ``value``."""
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value).strip())
    return cleaned.strip("._") or "structure"


def near_text(distance: float | None, what: str = "the ligand") -> str:
    """', 3.8 Å from the ligand', or '' when there is no ligand (distance None or infinite)."""
    if distance is None or distance == float("inf"):
        return ""
    return f", {distance:.1f} Å from {what}"


def rolled(labels: list[str], limit: int = 8) -> str:
    """Comma-separated labels, cut after ``limit`` with a pointer to the full list in the report."""
    if len(labels) <= limit:
        return ", ".join(labels)
    return ", ".join(labels[:limit]) + f" and {len(labels) - limit} more (full list in the JSON report)"


def sha256_file(path) -> str:
    """SHA-256 of a file's contents, read in chunks."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
