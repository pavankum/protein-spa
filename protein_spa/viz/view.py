"""What the viewers show: one topology plus coordinate frames, indexed like triage.

A ``StructureView`` decides which atoms are displayed (one conformer per atom,
optionally without water and monatomic ions), writes the PDB text the browser
parses, and serves coordinate frames one at a time. Atom indices everywhere in
spa_viz are positions in the source file's first model, so a triage finding
maps onto displayed atoms with ``shown_for``.

Trajectory frames (DCD) are read on the host, one per request, so a long run
never has to fit in the browser. Idea taken from MDClaw's viewer; this
implementation is independent of it.

Wire format of a frame: little-endian float32, all x then all y then all z,
in Angstrom, for the displayed atoms in display order.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from protein_spa.viz._util import signature
from protein_spa.viz.triage import AMINO, LIPIDS, NUCLEIC, WATER, read_pdb


def _one_conformer(atoms: dict) -> np.ndarray:
    """Mask keeping blank-altloc atoms and, per atom name, the best alternate."""
    alt = atoms["altloc"]
    keep = alt == ""
    best: dict = {}
    for i in np.flatnonzero(~keep):
        key = (atoms["chain"][i], atoms["resseq"][i], atoms["icode"][i], atoms["name"][i])
        score = (atoms["occupancy"][i], -ord(alt[i][0]))
        if key not in best or score > best[key][0]:
            best[key] = (score, i)
    for _, i in best.values():
        keep[i] = True
    return keep


class StructureView:
    """Display selection over a PDB file and optional matching DCD."""

    def __init__(self, structure_file: str, trajectory_file: str | None = None, *,
                 hide_solvent: bool | None = None, wrap: bool | None = None,
                 superpose: bool = False, max_frames: int = 500):
        self.pdb = Path(structure_file).expanduser().resolve(strict=True)
        if self.pdb.suffix.lower() not in (".pdb", ".ent"):
            raise ValueError("The viewer reads PDB files (.pdb/.ent)")
        self.dcd = Path(trajectory_file).expanduser().resolve(strict=True) if trajectory_file else None
        if self.dcd and self.dcd.suffix.lower() != ".dcd":
            raise ValueError("trajectory_file must be a DCD file")
        if type(max_frames) is not int or max_frames < 0:
            raise ValueError("max_frames must be a nonnegative integer (0 = all frames)")
        self._signature = signature(self.pdb)
        self._dcd_size = self.dcd.stat().st_size if self.dcd else None
        parsed = read_pdb(self.pdb)
        atoms = parsed["atoms"]
        self.header, self.n_source = parsed["header"], parsed["n_atoms"]
        self.warnings: list[str] = []

        conformer = _one_conformer(atoms)
        if not conformer.all():
            self.warnings.append(f"{int((~conformer).sum())} alternate-location atoms hidden "
                                 "(highest occupancy shown); triage lists them all.")
        if parsed["models"] > 1:
            self.warnings.append(f"Model 1 of {parsed['models']} shown.")

        resname = atoms["resname"]
        residue_key = list(zip(atoms["chain"].tolist(), atoms["resseq"].tolist(), atoms["icode"].tolist()))
        residue_size: dict = {}
        for k in residue_key:
            residue_size[k] = residue_size.get(k, 0) + 1
        polymer = np.isin(resname, list(AMINO | NUCLEIC))
        water = np.isin(resname, list(WATER))
        ion = np.array([residue_size[k] == 1 for k in residue_key]) & ~polymer & ~water
        lipid = np.isin(resname, list(LIPIDS))

        # Trajectory frames must line up atom for atom with the PDB.
        self.n_frames_source = 1
        if self.dcd:
            if not conformer.all() or parsed["models"] > 1:
                raise ValueError("A DCD needs a single-model topology PDB without alternate locations")
            from mdtraj.formats import DCDTrajectoryFile

            with DCDTrajectoryFile(str(self.dcd)) as handle:
                self.n_frames_source = len(handle)
                first, _, _ = handle.read(n_frames=1)
            if first.shape[1] != self.n_source:
                raise ValueError(f"PDB has {self.n_source} atoms but the DCD has {first.shape[1]}")
        self.hide_solvent = (self.dcd is not None) if hide_solvent is None else bool(hide_solvent)
        mask = conformer & ~(self.hide_solvent & (water | ion))
        if not mask.any():
            raise ValueError("Nothing left to display after hiding solvent")
        self.shown = np.flatnonzero(mask)
        self._position = np.full(self.n_source, -1, dtype=int)
        self._position[self.shown] = np.arange(len(self.shown))
        category = np.where(polymer, "polymer", np.where(water, "water", np.where(ion, "ion",
                            np.where(lipid, "lipid", "ligand"))))
        self.groups = {name: np.flatnonzero(category[self.shown] == name).tolist()
                       for name in ("polymer", "ligand", "lipid", "ion", "water")}

        cell = self.header.get("cell")
        self.cell = cell if cell and min(cell[:3]) > 2.0 else None
        if cell and not self.cell:
            self.warnings.append("Placeholder CRYST1 cell ignored (not periodic).")
        self.stride = max(1, math.ceil(self.n_frames_source / max_frames)) if max_frames else 1
        self.frame_sources = list(range(0, self.n_frames_source, self.stride))

        self._traj_top = None
        self._anchors = []
        self.wrap = bool(self.dcd and self.cell) if wrap is None else bool(wrap and self.cell)
        if wrap and self.dcd and not self.cell:
            self.warnings.append("No periodic cell: wrap skipped.")
        self.superpose = bool(superpose and self.dcd)
        if self.dcd and (self.wrap or self.superpose):
            self._prepare_trajectory_tools()

        self._xyz0 = atoms["xyz"]
        self._b = atoms["b"].astype(float)
        # Residue ordinal per source atom: a new residue starts whenever chain/resseq/icode changes.
        starts = np.ones(self.n_source, dtype=bool)
        if self.n_source > 1:
            same = ((atoms["chain"][1:] == atoms["chain"][:-1]) & (atoms["resseq"][1:] == atoms["resseq"][:-1])
                    & (atoms["icode"][1:] == atoms["icode"][:-1]))
            starts[1:] = ~same
        self._residue = np.cumsum(starts) - 1
        self._labels = [f"{c}/{r}{q}{i}".strip() for c, r, q, i in
                        zip(atoms["chain"].tolist(), resname.tolist(), atoms["resseq"].tolist(), atoms["icode"].tolist())]
        self._lines = parsed["lines"]
        self._conect = parsed["conect"]
        self._serials = atoms["serial"]
        self.frame0 = self.coordinates(0)
        self.pdb_text = self._write_pdb(self.frame0)

    # ------------------------------------------------------------------ frames
    def _prepare_trajectory_tools(self):
        import mdtraj as md

        top = md.load_topology(str(self.pdb))
        if top.n_atoms != self.n_source:
            self.warnings.append("mdtraj read a different atom count; wrap/superpose disabled.")
            self.wrap = self.superpose = False
            return
        self._traj_top = top
        self._backbone = top.select("backbone")
        # Anchor the wrap on the protein: without anchors a second chain across the box edge is
        # wrapped away from the first, and the viewer shows a split structure.
        from protein_spa.viz.analysis import protein_molecules
        self._anchors = protein_molecules(top, top.select("protein"))
        if self.superpose and len(self._backbone) < 3:
            self.warnings.append("No protein backbone: superpose disabled.")
            self.superpose = False
        self._reference = None

    def _source_xyz(self, source_index: int) -> np.ndarray:
        """Angstrom coordinates of every source atom for one trajectory frame."""
        if signature(self.pdb) != self._signature or (self.dcd and self.dcd.stat().st_size < self._dcd_size):
            raise ValueError("Input files changed; open them again")
        if not self.dcd:
            return self._xyz0
        from mdtraj.formats import DCDTrajectoryFile

        with DCDTrajectoryFile(str(self.dcd)) as handle:
            handle.seek(source_index)
            xyz, lengths, angles = handle.read(n_frames=1)
        xyz = xyz[0].astype(float)
        if not np.isfinite(xyz).all():
            raise ValueError(f"Frame {source_index} has non-finite coordinates")
        if self._traj_top is not None:
            import mdtraj as md

            frame = md.Trajectory(xyz[None] / 10.0, self._traj_top,
                                  unitcell_lengths=None if lengths is None else lengths / 10.0,
                                  unitcell_angles=angles)
            if self.wrap and lengths is not None:
                try:
                    frame.image_molecules(inplace=True, anchor_molecules=self._anchors or None)
                except Exception as exc:  # noqa: BLE001 - keep serving unwrapped frames
                    self.wrap = False
                    self.warnings.append(f"Wrap failed and was turned off: {exc}")
            if self.superpose:
                if self._reference is None:
                    self._reference = frame
                else:
                    frame.superpose(self._reference, atom_indices=self._backbone)
            xyz = frame.xyz[0] * 10.0
        return xyz

    def coordinates(self, frame: int) -> np.ndarray:
        if type(frame) is not int or not 0 <= frame < len(self.frame_sources):
            raise ValueError("Frame index out of range")
        if self.superpose and self._reference is None and frame != 0:
            self._source_xyz(self.frame_sources[0])
        return self._source_xyz(self.frame_sources[frame])[self.shown]

    def frame_bytes(self, frame: int) -> bytes:
        return np.ascontiguousarray(self.coordinates(frame).T, dtype="<f4").tobytes()

    # ------------------------------------------------------------------ mapping
    def shown_for(self, source_indices) -> list[int]:
        """Display indices for source-file atom indices; hidden atoms drop out."""
        idx = np.asarray([i for i in source_indices if 0 <= i < self.n_source], dtype=int)
        pos = self._position[idx] if len(idx) else idx
        return pos[pos >= 0].tolist()

    def focus(self, shown: list[int]) -> dict | None:
        if not shown:
            return None
        pts = self.frame0[shown]
        center = pts.mean(axis=0)
        radius = float(np.linalg.norm(pts - center, axis=1).max()) if len(pts) > 1 else 0.0
        return {"center": [round(float(v), 3) for v in center], "radius": round(max(radius, 4.0) + 3.0, 2)}

    def _residue_members(self, source_atom: int) -> list[int]:
        rid = self._residue[source_atom]       # ordinals are non-decreasing, so members are one run
        lo, hi = np.searchsorted(self._residue, [rid, rid + 1])
        return list(range(int(lo), int(hi)))

    def residue(self, source_atom: int) -> dict:
        """Displayed atoms, label and focus sphere of the residue containing a source atom."""
        if type(source_atom) is not int or not 0 <= source_atom < self.n_source:
            raise ValueError("Atom index out of range")
        shown = self.shown_for(self._residue_members(source_atom))
        return {"shown": shown, "focus": self.focus(shown), "label": self._labels[source_atom]}

    def annotate(self, triage: dict) -> dict:
        """Copy of a triage result with each finding (and confidence residue) mapped to display indices.

        Findings keep their source-file ``atoms``; ``shown`` lists the same atoms
        as positions in this view (hidden solvent and alternate locations drop
        out) and ``focus`` is the camera sphere around them.
        """
        if not triage.get("success"):
            return triage
        out = dict(triage)
        findings = []
        for f in triage["findings"]:
            shown = self.shown_for(f["atoms"])
            # Small findings also get their whole residues, drawn as sticks for chemical context.
            first_atom = {int(self._residue[i]): int(i) for i in reversed(f["atoms"]) if 0 <= i < self.n_source}
            context = []
            if len(first_atom) <= 12:
                for i in first_atom.values():
                    context.extend(self._residue_members(i))
                context = self.shown_for(sorted(context))
            findings.append({**f, "shown": shown, "context": context,
                             "focus": self.focus(context or shown) or {"center": f["center"], "radius": f["radius"]}})
        out["findings"] = findings
        conf = dict(triage.get("confidence") or {})
        if conf.get("per_residue"):
            residues = []
            for r in conf["per_residue"]:
                shown = self.shown_for(self._residue_members(r["atom"]))
                residues.append({**r, "shown": shown, "focus": self.focus(shown)})
            conf["per_residue"] = residues
        out["confidence"] = conf
        return out

    # ------------------------------------------------------------------ output
    def _write_pdb(self, xyz: np.ndarray) -> str:
        out = []
        if self.cell and not self.superpose:
            a, b, c, al, be, ga = self.cell
            out.append(f"CRYST1{a:9.3f}{b:9.3f}{c:9.3f}{al:7.2f}{be:7.2f}{ga:7.2f} P 1           1")
        previous_chain = None
        kept_serials = set()
        for k, i in enumerate(self.shown):
            line = self._lines[i].ljust(54)
            chain = line[21]
            if previous_chain is not None and chain != previous_chain:
                out.append("TER")
            previous_chain = chain
            x, y, z = xyz[k]
            line = line[:16] + " " + line[17:30] + f"{x:8.3f}{y:8.3f}{z:8.3f}" + line[54:]
            out.append(line)
            kept_serials.add(self._serials[i])
        out.append("TER")
        bonds: dict = {}
        for a, b in self._conect:
            if a in kept_serials and b in kept_serials:
                bonds.setdefault(a, []).append(b)
        for a, partners in bonds.items():
            for start in range(0, len(partners), 4):
                out.append("CONECT" + "".join(f"{p:>5}" for p in [a, *partners[start:start + 4]]))
        out.append("END")
        return "\n".join(out) + "\n"

    def info(self) -> dict:
        return {
            "structure_name": self.pdb.name, "structure_file": str(self.pdb),
            "trajectory_name": self.dcd.name if self.dcd else None,
            "trajectory_file": str(self.dcd) if self.dcd else None,
            "atom_count": int(len(self.shown)), "source_atom_count": self.n_source,
            "frame_count": len(self.frame_sources), "source_frames": self.n_frames_source,
            "stride": self.stride, "frame_bytes": int(len(self.shown)) * 12,
            "hide_solvent": self.hide_solvent, "wrap": self.wrap, "superpose": self.superpose,
            "show_cell": bool(self.cell) and not self.superpose,
            "groups": self.groups, "warnings": list(self.warnings),
            "bfactor_range": [round(float(v), 2) for v in np.percentile(self._b[self.shown], [5, 95])],
        }
