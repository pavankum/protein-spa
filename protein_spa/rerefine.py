"""Optional re-refinement of a crystal structure against its deposited data, with Phenix.

The steps and settings are "refinement 1" of OpenADMET's pxr_xtal_re-refinement
(https://github.com/OpenADMET/pxr_xtal_re-refinement, Apache-2.0, commit 8719bc9), with two
deliberate differences:

- That script always generates new R-free flags. The deposited model was refined against most of
  those reflections, so its R-free would look better than it is. Here the deposited flags are kept,
  and new ones are generated only when the entry has none.
- gemmi converts the deposited data instead of phenix.cif_as_mtz, which fails on some entries
  (4NY9, 5R7Y) and writes duplicate R-free columns for others. Where both work the values are equal.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import gemmi

from . import sources
from .chem import WATER
from .structure import coords, count_waters, is_protein_residue, min_distance, res_label

# Data columns as gemmi names them, in the reference script's order of preference.
DATA_LABELS = (("FP", "SIGFP"), ("IMEAN", "SIGIMEAN"),
               ("F(+)", "SIGF(+)", "F(-)", "SIGF(-)"), ("I(+)", "SIGI(+)", "I(-)", "SIGI(-)"))
FREE_LABEL = "FreeR_flag"
SETTINGS = ("refinement.refine.strategy=individual_sites+individual_adp+occupancies",
            "refinement.main.number_of_macro_cycles=5",
            "refinement.main.nqh_flips=True",
            "refinement.output.write_maps=False",
            "refinement.hydrogens.refine=riding",
            "refinement.main.ordered_solvent=True",
            "refinement.target_weights.optimize_xyz_weight=True",
            "refinement.target_weights.optimize_adp_weight=True")


def run(st: gemmi.Structure, pdb_id: str, workdir: Path, log) -> dict:
    """Refine ``st`` in place against the data deposited for ``pdb_id``; return the R-factors and files."""
    if not shutil.which("phenix.refine"):
        raise RuntimeError("--rerefine needs Phenix, and phenix.refine is not on the PATH; "
                           "run 'source <phenix folder>/phenix_env.sh' first")
    # shortcut: ready_set reads PDB format only, so longer ligand codes are refused; lift when it reads mmCIF.
    long_names = sorted({r.name for ch in st[0] for r in ch if len(r.name) > 3})
    if long_names:
        raise RuntimeError(f"--rerefine cannot handle residue names over three characters ({', '.join(long_names)}): "
                           "Phenix ready_set reads the PDB format only")
    shutil.rmtree(workdir, ignore_errors=True)  # results of an earlier run must not be mistaken for this one's
    workdir.mkdir(parents=True)
    sf, model, mtz = workdir / f"{pdb_id}-sf.cif", f"{pdb_id}.pdb", f"{pdb_id}-sf.mtz"
    sources.fetch_structure_factors(pdb_id, sf)
    labels, has_free = write_mtz(sf, workdir / mtz)
    st.write_pdb(str(workdir / model))
    print(f"Re-refining {pdb_id} with Phenix; this can take many minutes. Progress: {workdir / 'refine.log'}",
          file=sys.stderr)
    _phenix(workdir, "ready_set", f"{pdb_id}.updated.pdb", model)
    args = [mtz, f"{pdb_id}.updated.pdb", *SETTINGS, f"output.prefix={pdb_id}",
            f"refinement.main.nproc={_cores()}"]
    if (workdir / f"{pdb_id}.ligands.cif").exists():  # written for ligands outside Phenix's restraint library
        args.append(f"refinement.input.monomers.file_name={pdb_id}.ligands.cif")
    if not has_free:
        args.append("data_manager.fmodel.xray_data.r_free_flags.generate=True")
    text = _phenix(workdir, "refine", f"{pdb_id}_001.cif", *args)
    out = r_factors(text) | {"free_set": "deposited" if has_free else "generated", "data": ",".join(labels),
                             "model": str(workdir / f"{pdb_id}_001.cif"), "maps": str(workdir / f"{pdb_id}_001.mtz")}
    refined = gemmi.read_structure(out["model"])
    out["phenix"] = next((s.version for s in refined.meta.software if s.name.lower() == "phenix"), "(unknown version)")
    waters = count_waters(st)
    update_model(st, refined)
    _log(out, waters, count_waters(st), log)
    return out


def _phenix(workdir: Path, program: str, output: str, *args: str) -> str:
    """Run one Phenix program; return its log text. It must exit cleanly and write ``output``."""
    logfile = workdir / f"{program}.log"
    with open(logfile, "w", encoding="utf-8") as fh:
        code = subprocess.run([f"phenix.{program}", *args], cwd=workdir, stdout=fh, stderr=subprocess.STDOUT).returncode
    text = logfile.read_text(encoding="utf-8", errors="replace")
    if code or not (workdir / output).is_file():
        last = next((line.strip() for line in reversed(text.splitlines()) if line.strip()), "no output")
        raise RuntimeError(f"phenix.{program} failed ({last[:200]}); see {logfile}")
    return text


def _cores() -> int:
    """Cores this job may use: os.cpu_count() counts the whole machine, including a cluster's other jobs."""
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))
    return os.cpu_count() or 1


def write_mtz(sf_cif: Path, out: Path) -> tuple[tuple, bool]:
    """Write the measured data, with the R-free flags if usable, as MTZ; return the data labels and flag use.

    Only these columns are written, so Phenix has nothing to choose between.
    """
    mtz = gemmi.CifToMtz().convert_block_to_mtz(gemmi.as_refln_blocks(gemmi.cif.read(str(sf_cif)))[0])
    present = {c.label: c for c in mtz.columns}
    labels = next((group for group in DATA_LABELS if all(x in present for x in group)), None)
    if labels is None:
        raise RuntimeError(f"no measured amplitudes or intensities with sigmas in {sf_cif.name} "
                           f"(columns: {', '.join(present)})")
    has_free = FREE_LABEL in present and len({x for x in present[FREE_LABEL].array if x == x}) > 1
    keep = {"H", "K", "L", *labels} | ({FREE_LABEL} if has_free else set())
    for i in reversed([i for i, c in enumerate(mtz.columns) if c.label not in keep]):
        mtz.remove_column(i)
    mtz.write_to_file(str(out))
    return labels, has_free


def r_factors(text: str) -> dict:
    """R-work and R-free before and after refinement, from a phenix.refine log (same free set for both).

    'Before' is the first value after bulk-solvent correction and scaling. The log's own 'Start R-work'
    line precedes both, so it is far too high (R-free 0.63 for 4W53) and any run would look like a success.
    """
    start = re.search(r"bulk-solvent and scaling: r\(all,work,free\)=[\d.]+ ([\d.]+) ([\d.]+)", text)
    final = re.search(r"Final R-work = ([\d.]+), R-free = ([\d.]+)", text)
    if not (start and final):
        raise RuntimeError("phenix.refine finished without reporting its R-factors before and after refinement")
    return {"start_r_work": float(start[1]), "start_r_free": float(start[2]),
            "final_r_work": float(final[1]), "final_r_free": float(final[2])}


def update_model(st: gemmi.Structure, refined: gemmi.Structure) -> None:
    """Move refined atoms into ``st``, which keeps the deposited sequence, assemblies and chain labels.

    Phenix puts the waters it adds in a chain of their own ('S'), which belongs to no biological
    assembly; each one joins the nearest protein chain instead.
    """
    refined.remove_hydrogens()
    new = {(ch.name, str(r.seqid), r.name): r for ch in refined[0] for r in ch}
    for ch in st[0]:
        for i in reversed(range(len(ch))):
            res = ch[i]
            ref = new.pop((ch.name, str(res.seqid), res.name), None)
            if ref is not None:
                while len(res):
                    del res[0]
                for atom in ref:
                    res.add_atom(atom)
            elif res.name in WATER:
                del ch[i]
            else:
                raise RuntimeError(f"{res_label(ch.name, res)} is missing from the re-refined model")
    chains = [(ch, coords([a for r in ch for a in r])) for ch in st[0] if any(is_protein_residue(r) for r in ch)]
    for (name, seqid, resname), res in new.items():
        if resname not in WATER:
            raise RuntimeError(f"unexpected residue {resname} {seqid} ({name}) in the re-refined model")
        xyz = coords(res)
        ch = min(chains, key=lambda c: min_distance(c[1], xyz))[0]
        last = ch[-1]
        res.seqid = gemmi.SeqId(max(r.seqid.num for r in ch) + 1, " ")
        res.subchain, res.entity_id, res.entity_type = last.subchain, last.entity_id, gemmi.EntityType.Water
        ch.add_residue(res)
    # gemmi cannot build an assembly that names a label with no residues left (a chain that lost all its waters).
    left = {r.subchain for ch in st[0] for r in ch}
    for assembly in st.assemblies:
        for generator in assembly.generators:
            generator.subchains = [x for x in generator.subchains if x in left]


def _log(out: dict, waters_before: int, waters_after: int, log) -> None:
    change = f"R-free {out['start_r_free']:.3f} → {out['final_r_free']:.3f}"
    log.changed(f"Whole model re-refined with Phenix {out['phenix']} against the deposited data: {change}, "
                f"R {out['start_r_work']:.3f} → {out['final_r_work']:.3f}; waters {waters_before} → {waters_after}",
                ("II.3",))
    log.review(f"Re-refinement moved the ligand and site atoms: check them against the new map ({out['maps']}). The "
               "deposited coordinate error and RSCC no longer apply, so II.4 and II.6 are UNKNOWN", ("II.4", "II.6"),
               distance=0.0)
    if out["final_r_free"] >= out["start_r_free"]:
        log.review(f"Re-refinement did not improve the model ({change}): rerun without --rerefine to prepare the "
                   "deposited one", ("II.3",))
    if out["free_set"] == "generated":
        log.review("The entry has no R-free set, so Phenix chose one the deposited model was refined against: the "
                   "R-free values look better than they are", ("II.3",))
