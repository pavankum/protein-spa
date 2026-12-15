"""Resolve the input (PDB ID, PDB file or mmCIF file) and fetch reference data.

Network access is used only for: downloading an entry by PDB ID, its
diffraction data (with ``--rerefine``), the wwPDB validation report (ligand
RSCC, II.6) and Chemical Component Dictionary SMILES (ligand bond orders and
stereochemistry, IV.1-IV.2). All of it can be switched off with ``offline=True``.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import re
import shutil
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

from .util import sha256_file

PDB_ID_RE = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
_UA = {"User-Agent": "protein-spa"}
RCSB_ENTRY = "https://files.rcsb.org/download/{id}.cif"
RCSB_STRUCTURE_FACTORS = "https://files.rcsb.org/download/{id}-sf.cif"
RCSB_VALIDATION = "https://files.rcsb.org/pub/pdb/validation_reports/{mid}/{id}/{id}_validation.xml.gz"
RCSB_CHEMCOMP = "https://data.rcsb.org/rest/v1/core/chemcomp/{code}"


class InputError(RuntimeError):
    """The input could not be found, downloaded or read."""


@dataclass
class Source:
    path: Path
    pdb_id: str | None
    downloaded: bool
    sha256: str
    fmt: str  # "pdb" or "cif"
    given: str


def _file_format(path: Path) -> str:
    name = path.name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    if name.endswith((".cif", ".mmcif")):
        return "cif"
    if name.endswith((".pdb", ".ent")):
        return "pdb"
    # Fall back to sniffing the first bytes.
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    with opener(path, "rt", errors="replace") as fh:
        head = fh.read(2048)
    return "cif" if head.lstrip().startswith("data_") else "pdb"


def _download(url: str, dest: Path, timeout: float = 60.0) -> None:
    req = urllib.request.Request(url, headers=_UA)
    with urllib.request.urlopen(req, timeout=timeout) as resp, open(dest, "wb") as out:
        shutil.copyfileobj(resp, out)


def is_pdb_id(text: str) -> bool:
    return bool(PDB_ID_RE.match(text))


def resolve(src: str, workdir: Path, offline: bool = False) -> Source:
    """Return a local file for ``src``: an existing path, or a PDB ID to download."""
    path = Path(src).expanduser()
    if path.exists():
        if path.is_dir():
            raise InputError(f"{src} is a directory, not a structure file")
        return Source(path.resolve(), None, False, sha256_file(path), _file_format(path), src)
    if not is_pdb_id(src):
        raise InputError(f"{src!r} is neither an existing file nor a 4-character PDB ID")
    if offline:
        raise InputError(f"{src} is a PDB ID but network access is disabled (--offline)")
    pdb_id = src.upper()
    workdir.mkdir(parents=True, exist_ok=True)
    dest = workdir / f"{pdb_id}.cif"
    try:
        _download(RCSB_ENTRY.format(id=pdb_id), dest)
    except (urllib.error.URLError, OSError) as exc:
        raise InputError(f"could not download {pdb_id} from the RCSB: {exc}") from exc
    return Source(dest, pdb_id, True, sha256_file(dest), "cif", src)


def fetch_structure_factors(pdb_id: str, dest: Path) -> None:
    """Download the diffraction data deposited with an entry."""
    try:
        _download(RCSB_STRUCTURE_FACTORS.format(id=pdb_id), dest)
    except (urllib.error.URLError, OSError) as exc:
        raise InputError(f"could not download the diffraction data of {pdb_id} from the RCSB: {exc}") from exc


def fetch_validation(pdb_id: str, workdir: Path) -> Path | None:
    """Download the wwPDB validation report XML; None if unavailable."""
    pid = pdb_id.lower()
    dest = workdir / f"{pid}_validation.xml.gz"
    try:
        _download(RCSB_VALIDATION.format(mid=pid[1:3], id=pid), dest)
    except (urllib.error.URLError, OSError):
        return None
    return dest


def parse_validation(path: Path) -> dict:
    """Extract global metrics and per-residue RSCC/occupancy from a report."""
    out: dict = {"global": {}, "residues": {}}
    with gzip.open(path, "rb") as fh:
        for _, elem in ET.iterparse(fh, events=("end",)):
            if elem.tag == "Entry":
                out["global"] = dict(elem.attrib)
            elif elem.tag == "ModelledSubgroup" and elem.get("model", "1") == "1":
                key = (elem.get("chain", ""), int(elem.get("resnum", "0")),
                       (elem.get("icode") or " ").strip(), elem.get("resname", ""))
                rec = {"altcode": (elem.get("altcode") or " ").strip()}
                for attr in ("rscc", "rsr", "avgoccu", "owab"):
                    if elem.get(attr) not in (None, ""):
                        try:
                            rec[attr] = float(elem.get(attr))
                        except ValueError:
                            pass
                out["residues"].setdefault(key, []).append(rec)
                elem.clear()
    return out


def fetch_ccd_smiles(code: str, cache_dir: Path, offline: bool = False) -> str | None:
    """Stereo SMILES for a Chemical Component Dictionary code, cached on disk."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache = cache_dir / f"ccd_{code}.json"
    data = None
    if cache.exists():
        data = json.loads(cache.read_text())
    elif not offline:
        try:
            req = urllib.request.Request(RCSB_CHEMCOMP.format(code=code), headers=_UA)
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = json.load(resp)
            cache.write_text(json.dumps(data))
        except (urllib.error.URLError, OSError, ValueError):
            return None
    if not data:
        return None
    desc = data.get("rcsb_chem_comp_descriptor") or {}
    return desc.get("SMILES_stereo") or desc.get("SMILES")
