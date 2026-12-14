"""Write one self-contained HTML viewer page for a structure (and trajectory).

The page embeds the displayed structure (gzip+base64 PDB text), a subset of
trajectory frames (gzip+base64 float32), and the triage findings mapped to the
displayed atoms. Mol* itself loads from jsDelivr (pinned, SRI-checked), so the
file needs network access to that CDN but nothing else, and no server.
"""

from __future__ import annotations

import base64
import gzip
from pathlib import Path

import numpy as np

from protein_spa.viz import __version__
from protein_spa.viz._util import MOLSTAR_VERSION, default_output_dir, error, now_iso, sanitize_name
from protein_spa.viz.pages import render_page


def _pack(raw: bytes) -> str:
    return base64.b64encode(gzip.compress(raw, compresslevel=6, mtime=0)).decode("ascii")


def _frames_blob(view, picks: list[int]) -> str:
    return _pack(b"".join(view.frame_bytes(int(i)) for i in picks))


def export_viewer_page(structure_file: str, trajectory_file: str | None = None, output_dir: str | None = None,
                       output_name: str | None = None, title: str | None = None, max_frames: int = 200,
                       max_bytes: int = 8_000_000, hide_solvent: bool | None = None, wrap: bool | None = None,
                       superpose: bool = False, include_triage: bool = True, *, view=None, triage=None) -> dict:
    """Export a standalone viewer page (.html) with embedded structure, frames and triage.

    Frames are sampled evenly; if the page would exceed max_bytes, fewer frames
    are kept (the first frame always is). Returns the file path, its size and
    which source frames were included.
    """
    from protein_spa.viz.triage import triage_structure
    from protein_spa.viz.view import StructureView

    if type(max_frames) is not int or max_frames < 1:
        return error("export_max_frames_invalid", "max_frames must be a positive integer")
    if type(max_bytes) is not int or max_bytes < 100_000:
        return error("export_max_bytes_invalid", "max_bytes must be an integer >= 100000")
    try:
        if view is None:
            view = StructureView(structure_file, trajectory_file, hide_solvent=hide_solvent, wrap=wrap,
                                 superpose=superpose, max_frames=0)
    except (OSError, ValueError) as exc:
        return error("export_open_failed", str(exc))
    if include_triage and triage is None:
        triage = triage_structure(str(view.pdb))
    annotated = view.annotate(triage) if include_triage and triage and triage.get("success") else None
    if annotated:
        # Source-file indices are not useful in the page; display indices are kept.
        annotated = {**annotated, "findings": [{k: v for k, v in f.items() if k != "atoms"} for f in annotated["findings"]]}

    info = view.info()
    available = info["frame_count"]
    pdb_blob = _pack(view.pdb_text.encode())
    base = dict(info)
    base.update({"default_color": "plddt" if annotated and annotated["confidence"].get("kind") == "plddt" else "chain",
                 "exported_at": now_iso(), "exporter": f"spa_viz {__version__}", "molstar": MOLSTAR_VERSION})

    def build(count: int):
        picks = sorted(set(np.linspace(0, available - 1, count).round().astype(int).tolist()))
        page_info = {**base, "frame_count": len(picks),
                     "frame_sources": [view.frame_sources[i] for i in picks], "stride": 1}
        data = {"info": page_info, "triage": annotated, "pdb_gz": pdb_blob,
                "frames_gz": _frames_blob(view, picks) if len(picks) > 1 else None}
        page = render_page("static", data=data, title=title or f"{info['structure_name']} · protein-spa")
        return picks, page.encode("utf-8")

    count = min(max_frames, available)
    picks, page = build(count)
    if len(page) > max_bytes and len(picks) > 1:
        _, single = build(1)
        per_frame = (len(page) - len(single)) / (len(picks) - 1)
        count = max(1, int((max_bytes - len(single)) / per_frame) + 1)
        picks, page = build(count)
        while len(page) > max_bytes and count > 1:     # compression varies a little with frame count
            count = max(1, int(count * 0.9))
            picks, page = build(count)
    if len(page) > max_bytes:
        return error("export_too_large", f"The structure alone needs {len(page):,} bytes (> max_bytes {max_bytes:,})",
                     hints=["Raise max_bytes, or hide solvent (hide_solvent=True)."])
    out_dir = Path(output_dir).expanduser().resolve() if output_dir else default_output_dir("exports")
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = sanitize_name(output_name or (Path(info["structure_name"]).stem + (f"_{Path(info['trajectory_name']).stem}" if info["trajectory_name"] else "")))
    path = out_dir / f"{stem}.viewer.html"
    path.write_bytes(page)
    notes = []
    if len(picks) < min(max_frames, available):
        notes.append(f"Kept {len(picks)} of {available} frames to stay under {max_bytes:,} bytes.")
    return {"success": True, "output_file": str(path), "page_bytes": len(page), "frames": len(picks),
            "source_frames": [view.frame_sources[i] for i in picks][:20] + (["…"] if len(picks) > 20 else []),
            "atoms": info["atom_count"], "findings": len(annotated["findings"]) if annotated else 0,
            "notes": notes, "requires_network": f"cdn.jsdelivr.net (Mol* {MOLSTAR_VERSION})"}
