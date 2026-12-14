"""Change log and checklist report.

The change log follows the format in
``.claude/skills/protein-prep-checklist/SKILL.md``: one bullet per change,
one line each, grouped under fixed headings, every bullet tagged with the
checklist item(s) it addresses. Entries are recorded when the change is
made, never reconstructed afterwards.
"""

from __future__ import annotations

import datetime as _dt
import json
import re
from dataclasses import asdict, dataclass, field

SECTIONS = (
    ("removed", "Removed"),
    ("added", "Added or rebuilt"),
    ("changed", "Changed"),
    ("kept", "Kept on purpose"),
    ("review", "Needs your review"),
    ("tool", "Tool messages"),
)
_SECTION_KEYS = {k for k, _ in SECTIONS}


@dataclass
class Entry:
    section: str
    text: str
    items: tuple[str, ...] = ()
    distance: float | None = None  # Å to the ligand of interest, for ordering
    detail: list[str] = field(default_factory=list)  # full lists, JSON only


_CHAIN = re.compile(r"(\d[A-Za-z]?) \(([A-Za-z0-9]{1,4})\)")
_DIST = re.compile(r"(\d+\.\d+) Å")


def collapse_copies(entries: list[Entry]) -> list[tuple[str, tuple]]:
    """Merge entries that differ only in chain ID and distances (copies in an oligomer).

    'Tyr 237 (A) ... 3.6 Å' and 'Tyr 237 (B) ... 3.7 Å' become 'Tyr 237 (A, B) ... 3.6–3.7 Å'.
    Entries naming more than one chain are never merged.
    """
    groups: dict = {}
    order = []
    for e in entries:
        chains = {m.group(2) for m in _CHAIN.finditer(e.text)}
        if len(chains) != 1:
            key = ("single", id(e))
        else:
            norm = _DIST.sub("# Å", _CHAIN.sub(lambda m: f"{m.group(1)} (#)", e.text))
            key = (norm, e.items)
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(e)
    out = []
    for key in order:
        group = groups[key]
        first = group[0]
        if len(group) == 1:
            out.append((first.text, first.items))
            continue
        chains = sorted({m.group(2) for e in group for m in _CHAIN.finditer(e.text)})
        text = _CHAIN.sub(lambda m: f"{m.group(1)} ({', '.join(chains)})", first.text)
        values = [[m.group(1) for m in _DIST.finditer(e.text)] for e in group]
        if all(len(v) == len(values[0]) for v in values):
            counter = iter(range(len(values[0])))

            def span(m, values=values, counter=counter):
                i = next(counter)
                nums = [float(v[i]) for v in values]
                decimals = len(m.group(1).split(".")[1])
                lo, hi = min(nums), max(nums)
                return (f"{lo:.{decimals}f} Å" if lo == hi else f"{lo:.{decimals}f}–{hi:.{decimals}f} Å")

            text = _DIST.sub(span, text)
        out.append((text, first.items))
    return out


class ChangeLog:
    """Collects change entries and renders them as Markdown or JSON."""

    def __init__(self) -> None:
        self.entries: list[Entry] = []
        self.header: dict[str, str] = {}

    def add(self, section: str, text: str, items=(), distance=None, detail=None) -> Entry:
        if section not in _SECTION_KEYS:
            raise ValueError(f"unknown change-log section {section!r}")
        if isinstance(items, str):
            items = (items,)
        entry = Entry(section, text.strip(), tuple(items), distance, list(detail or []))
        self.entries.append(entry)
        return entry

    def removed(self, text, items=(), **kw):
        return self.add("removed", text, items, **kw)

    def added(self, text, items=(), **kw):
        return self.add("added", text, items, **kw)

    def changed(self, text, items=(), **kw):
        return self.add("changed", text, items, **kw)

    def kept(self, text, items=(), **kw):
        return self.add("kept", text, items, **kw)

    def review(self, text, items=(), **kw):
        return self.add("review", text, items, **kw)

    def tool(self, text, items=(), **kw):
        return self.add("tool", text, items, **kw)

    def section(self, key: str) -> list[Entry]:
        found = [e for e in self.entries if e.section == key]
        if key == "review":
            # Open questions nearest the ligand first; unplaced ones keep order.
            found.sort(key=lambda e: (e.distance is None, e.distance or 0.0))
        return found

    def render_markdown(self, title: str, date: str | None = None) -> str:
        date = date or _dt.date.today().isoformat()
        lines = [f"# Preparation log: {title}, {date}", ""]
        for key, value in self.header.items():
            lines.append(f"- **{key}:** {value}")
        for key, heading in SECTIONS:
            entries = self.section(key)
            if not entries:
                continue
            lines += ["", f"## {heading}"]
            for text, items in collapse_copies(entries):
                tag = f" [{', '.join(items)}]" if items else ""
                lines.append(f"- {text}{tag}")
        return "\n".join(lines) + "\n"

    def to_dict(self) -> dict:
        return {"header": self.header, "entries": [asdict(e) for e in self.entries]}


# --------------------------------------------------------------------------
# Checklist report

ITEM_TITLES = {
    "I.1": "Protein construct and sequence", "I.2": "Biological assembly",
    "I.3": "Assay conditions", "I.4": "Bound components", "I.5": "Membrane environment",
    "II.1": "Experimental basis", "II.2": "Resolution", "II.3": "R-free and R − R-free gap",
    "II.4": "Coordinate error", "II.5": "Iridium classification", "II.6": "Ligand density (RSCC)",
    "II.7": "Occupancy", "II.8": "B-factors", "II.9": "Completeness near the ligand",
    "II.10": "Alternate conformations", "II.11": "Crystal contacts", "II.12": "Waters and additives",
    "II.13": "Covalent binding", "II.14": "Ligand similarity", "II.15": "Crystallisation conditions",
    "II.16": "Selection rationale",
    "III.1": "Missing side chains and atoms", "III.2": "Missing loops", "III.3": "Chain breaks and termini",
    "III.4": "Alternate locations", "III.5": "HIS/ASN/GLN orientations", "III.6": "Disulfide bonds",
    "III.7": "Protonation and tautomeric states", "III.8": "Catalytic residues and metals",
    "III.9": "Hydrogen placement", "III.10": "Automated tools: manual inspection",
    "IV.1": "Ligand chemical identity", "IV.2": "Ligand stereochemistry",
    "IV.3": "Ligand protonation and tautomers", "IV.4": "Binding pose and alignment",
    "IV.5": "Ligand rotamers and ring flips", "IV.6": "Protein–ligand contacts",
    "IV.7": "Waters overlapping the ligand", "IV.8": "Independent review",
    "V.1": "Protein force field", "V.2": "Ligand parameters", "V.3": "Nonstandard components",
    "V.4": "Force-field compatibility", "V.5": "Complex assembly", "V.6": "Parameter and topology audit",
    "VI.1": "Water model", "VI.2": "Crystallographic waters and ions", "VI.3": "Neutralisation and salt",
    "VI.4": "Ion placement", "VI.5": "Solvation box", "VI.6": "Membrane systems",
    "VI.7": "Periodicity and long-range electrostatics",
    "VII.1": "Ensemble and conditions", "VII.2": "Thermostat and barostat",
    "VII.3": "Constraints and timestep", "VII.4": "Nonbonded settings", "VII.5": "Minimisation",
    "VII.6": "Equilibration protocol", "VII.7": "Input-file and topology checks",
    "VII.8": "Reproducibility record",
    "VIII.1": "Minimisation behaviour", "VIII.2": "Early energy and temperature",
    "VIII.3": "Protein structural integrity", "VIII.4": "Ligand pose and contacts",
    "VIII.5": "Metals and cofactors", "VIII.6": "Solvent and box behaviour",
}
STATUSES = ("PASS", "REVIEW", "ACTION", "UNKNOWN", "N/A")
_DOWNSTREAM = "Not done by this tool: belongs to system set-up or MD, after preparation."


def _item_key(item: str):
    roman = {"I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6, "VII": 7, "VIII": 8}
    part, num = item.split(".")
    return roman[part], int(num)


class Checklist:
    """Status per checklist item. PASS only for checks that were actually run."""

    def __init__(self) -> None:
        self.items: dict[str, tuple[str, str]] = {}

    def set(self, item: str, status: str, finding: str) -> None:
        if item not in ITEM_TITLES:
            raise ValueError(f"unknown checklist item {item!r}")
        if status not in STATUSES:
            raise ValueError(f"unknown status {status!r}")
        # Never let a later PASS hide an earlier problem for the same item.
        rank = {"ACTION": 0, "REVIEW": 1, "UNKNOWN": 2, "PASS": 3, "N/A": 4}
        if item in self.items:
            old_status, old_finding = self.items[item]
            if rank[old_status] < rank[status]:
                status = old_status
            finding = f"{old_finding} {finding}".strip() if finding not in old_finding else old_finding
        self.items[item] = (status, finding)

    def resolved(self) -> dict[str, tuple[str, str]]:
        out = {}
        for item in sorted(ITEM_TITLES, key=_item_key):
            if item in self.items:
                out[item] = self.items[item]
            elif item.startswith(("VI.", "VII.", "VIII.")):
                out[item] = ("N/A", _DOWNSTREAM)
            else:
                out[item] = ("UNKNOWN", "Not checked by this tool.")
        return out

    def render_markdown(self, title: str) -> str:
        lines = [f"# Checklist report: {title}", "",
                 "Status is PASS (inspected and supported), REVIEW (needs judgement), "
                 "ACTION (needs correction), UNKNOWN (no evidence) or N/A. "
                 "A tool finishing without errors is never counted as PASS.", "",
                 "| ID | Item | Status | Finding |", "|---|---|---|---|"]
        for item, (status, finding) in self.resolved().items():
            finding = finding.replace("|", "\\|")
            lines.append(f"| {item} | {ITEM_TITLES[item]} | {status} | {finding} |")
        counts: dict[str, int] = {}
        for status, _ in self.resolved().values():
            counts[status] = counts.get(status, 0) + 1
        lines += ["", "Totals: " + ", ".join(f"{s} {counts.get(s, 0)}" for s in STATUSES)]
        return "\n".join(lines) + "\n"

    def to_dict(self) -> dict:
        return {k: {"status": s, "finding": f} for k, (s, f) in self.resolved().items()}


def dump_json(path, payload) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, default=str)
