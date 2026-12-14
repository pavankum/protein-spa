"""A written record of what a person or multimodal model saw in a preview.

The tool records a judgement; it does not make one. Each review stores the
SHA-256 of the image it refers to, so a later re-render cannot silently
inherit an old verdict, and lists which checks were actually looked at.
Visual review is a coarse accident check (framing, missing components, an ion
in the pocket); it says nothing about protonation, parameters or force fields.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from protein_spa.viz._util import default_output_dir, error, now_iso, sanitize_name, write_json

VERDICTS = ("looks_ok", "needs_attention", "blocked", "not_reviewed")
REVIEWERS = ("human", "multimodal_llm", "not_available")

# Things a picture can actually show during protein preparation.
DEFAULT_CHECKS = {
    "framing": "The molecule (or the highlighted site) is fully in frame and recognisable.",
    "components": "Expected chains, ligands, cofactors and ions are present; nothing obviously extra.",
    "flagged_site": "The highlighted triage finding looks as described (e.g. empty Cys/His cluster).",
    "ligand_pose": "Ligands sit in a plausible pocket, not floating or buried in the backbone.",
    "termini_and_gaps": "Chain ends and gaps are where expected; no long spaghetti tails kept by mistake.",
    "solvent_box": "For solvated systems: the solute is inside the box with solvent on every side.",
}
LIMITATIONS = [
    "A picture cannot show protonation states, tautomers, charges or parameter correctness.",
    "Passing visual review is not evidence that preparation is correct (cf. Braun et al. §4.3.1 p.11: "
    "valid-but-unintended systems run without error).",
]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def register_visual_review(image_path: str | None = None, verdict: str = "not_reviewed",
                           reviewer: str = "not_available", summary: str = "",
                           checks: dict | None = None, findings: list | None = None,
                           structure_file: str | None = None, triage_finding_id: str | None = None,
                           reviewer_model: str | None = None, output_dir: str | None = None,
                           output_name: str | None = None) -> dict:
    """Record a visual QA review of a preview image as JSON.

    verdict: looks_ok | needs_attention | blocked | not_reviewed.
    reviewer: human | multimodal_llm | not_available.
    checks: {check_name: "pass"|"fail"|"unclear"|"not_checked"} for any of the
    default checks (framing, components, flagged_site, ligand_pose,
    termini_and_gaps, solvent_box) or your own. findings: free-text items.
    Returns the review path and whether the user must confirm before continuing
    (verdict needs_attention/blocked, or any failed check).
    """
    if verdict not in VERDICTS:
        return error("review_verdict_invalid", f"verdict must be one of {VERDICTS}")
    if reviewer not in REVIEWERS:
        return error("review_reviewer_invalid", f"reviewer must be one of {REVIEWERS}")
    image = None
    if image_path:
        image = Path(image_path).expanduser().resolve()
        if not image.is_file():
            return error("review_image_not_found", f"No such image: {image}")
    if isinstance(checks, str):
        try:
            checks = json.loads(checks)
        except ValueError:
            return error("review_checks_invalid", "checks must be a JSON object")
    checks = dict(checks or {})
    allowed = {"pass", "fail", "unclear", "not_checked"}
    bad = {k: v for k, v in checks.items() if v not in allowed}
    if bad:
        return error("review_checks_invalid", f"Check results must be one of {sorted(allowed)}: {bad}")
    results = {name: {"question": text, "result": checks.pop(name, "not_checked")}
               for name, text in DEFAULT_CHECKS.items()}
    results.update({name: {"question": name, "result": value} for name, value in checks.items()})
    if reviewer == "not_available" and verdict != "not_reviewed":
        return error("review_inconsistent", "reviewer='not_available' can only record verdict='not_reviewed'")
    failed = [k for k, v in results.items() if v["result"] == "fail"]
    requires_confirmation = verdict in ("needs_attention", "blocked") or bool(failed)
    out_dir = Path(output_dir).expanduser().resolve() if output_dir else default_output_dir("reviews")
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = sanitize_name(output_name or (image.stem if image else "review"))
    path = out_dir / f"{stem}.review.json"
    k = 1
    while path.exists():
        k += 1
        path = out_dir / f"{stem}.review{k}.json"
    record = {
        "created_at": now_iso(), "tool": "register_visual_review",
        "image_path": str(image) if image else None, "image_sha256": _sha256(image) if image else None,
        "structure_file": str(Path(structure_file).expanduser().resolve()) if structure_file else None,
        "triage_finding_id": triage_finding_id, "reviewer": reviewer, "reviewer_model": reviewer_model,
        "verdict": verdict, "summary": summary, "checks": results,
        "findings": [str(f) for f in (findings or [])], "failed_checks": failed,
        "requires_user_confirmation": requires_confirmation, "limitations": LIMITATIONS,
    }
    write_json(path, record)
    return {"success": True, "review_file": str(path), "verdict": verdict, "failed_checks": failed,
            "requires_user_confirmation": requires_confirmation}


def list_visual_reviews(output_dir: str | None = None, structure_file: str | None = None) -> dict:
    """Saved reviews (newest first), optionally only those for one structure."""
    out_dir = Path(output_dir).expanduser().resolve() if output_dir else default_output_dir("reviews")
    target = str(Path(structure_file).expanduser().resolve()) if structure_file else None
    reviews = []
    for path in sorted(out_dir.glob("*.review*.json"), key=lambda p: p.stat().st_mtime, reverse=True):
        try:
            data = json.loads(path.read_text())
        except (OSError, ValueError):
            continue
        if target and data.get("structure_file") != target:
            continue
        reviews.append({"review_file": str(path), "created_at": data.get("created_at"), "verdict": data.get("verdict"),
                        "reviewer": data.get("reviewer"), "summary": data.get("summary"),
                        "image_path": data.get("image_path"), "failed_checks": data.get("failed_checks", []),
                        "triage_finding_id": data.get("triage_finding_id")})
    return {"success": True, "reviews": reviews}
