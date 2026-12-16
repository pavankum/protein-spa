"""End-to-end preparation, in checklist order.

I   define the system     -> selection, inventory, assay conditions
II  assess the structure  -> global and binding-site criteria (on the input)
III prepare the protein   -> altlocs, clashes, loops, side chains, caps, protonation, hydrogens
IV  ligand chemistry      -> bond orders, stereochemistry, proposed protonation
V   force-field audit     -> ff14SB template check, net charge, clashes, duplicates
"""

from __future__ import annotations

import datetime as _dt
import platform
from dataclasses import asdict, dataclass, field
from pathlib import Path

import gemmi
import numpy as np

from . import __version__
from . import assess, clean, components, ligand, parametrize, protonation, rerefine, sources, structure, validate
from .parametrize import ParamOptions
from .build_openmm import OpenMMBackend, build_loops
from .caps import detect_caps
from .changelog import ChangeLog, Checklist, dump_json
from .chem import AMBIGUOUS_EXCIPIENTS, AMBER_VARIANTS, CAPS, FF_IONS, ION_CHARGE, STATE_WORDS
from .finalize import (detect_flips, detect_states, normalise, order_and_segment, pdb_text,
                       snapshot_flippable)
from .structure import coords, is_protein_residue, res_label, subset


DEFAULT_PH = 7.4


@dataclass(kw_only=True)
class Options(ParamOptions):
    """Everything a run needs. The solvation, ion, force-field and export settings are inherited from
    parametrize.ParamOptions, so each is declared once."""
    source: str
    outdir: Path | None = None
    name: str | None = None
    backend: str = "auto"            # auto | spruce | openmm
    ph: float | None = None           # assay pH; None -> 7.4, flagged as an assumption
    temperature: float | None = None
    ligand: str | None = None         # RES | CHAIN:RES:NUM | CHAIN:NUM | none
    ligand_smiles: str | None = None
    target_smiles: str | None = None
    keep: tuple = ()
    remove: tuple = ()
    chains: tuple = ()
    assembly: str = "auto"
    waters: str = "all"               # all | site | none
    build_loops: bool = True
    max_loop: int = 15
    plddt_cutoff: float = 70.0
    predicted: str = "auto"           # auto | yes | no
    site_cutoff: float = 6.0
    near_cutoff: float = 8.0
    pka_margin: float = 1.0
    ligand_protonation: str = "auto"  # auto | openeye | none
    residue_names: str = "amber"      # amber | pdb
    offline: bool = False
    rerefine: bool = False            # re-refine against the deposited data with Phenix (see rerefine.py)
    parametrize: bool = True          # run the OpenFF Interchange stage (settings: ParamOptions)
    # Settings that usually come from prep_input.json (see config.py)
    ph_known: bool = True             # False: the pH is a placeholder, flagged as an assumption
    expected_method: str | None = None
    expected_resolution: float | None = None
    copy_selection: dict | None = None
    altloc_overrides: dict | None = None
    site_residues: tuple | None = None
    extra_additives: tuple = ()
    extra_cofactors: tuple = ()
    keep_additives: bool = False
    discard_cofactors: bool = False
    discard_ions: bool = False
    water_distance: float | None = None
    water_min_occupancy: float | None = None
    water_max_b: float | None = None
    cap_termini: bool = True
    cap_internal_only: bool = False
    residue_overrides: tuple | None = None
    titration_exclude: tuple | None = None
    his_ambiguous: str | None = None
    propka_enabled: bool = True
    pka_file: str | None = None
    flips: bool = True
    ligand_net_charge: int | None = None
    config_path: str | None = None
    extra: dict = field(default_factory=dict)


def ph_assumed(opts: "Options") -> bool:
    return opts.ph is None or not opts.ph_known


@dataclass
class Context:
    """Everything known after the non-destructive steps (used by `inspect` too)."""
    opts: Options
    log: ChangeLog
    checklist: Checklist
    src: sources.Source
    meta: structure.Metadata
    input_st: gemmi.Structure
    sel: gemmi.Structure
    comps: list
    lig_xyz: np.ndarray
    validation: dict | None
    report: dict


def _choose_backend(name: str, log, flips: bool = True):
    from .build_spruce import SpruceBackend, available
    if name in ("auto", "spruce"):
        ok, why = available()
        if ok:
            return SpruceBackend(flips=flips)
        if name == "spruce":
            raise RuntimeError(f"Spruce backend requested but unavailable: {why}")
        log.tool(f"OpenEye Spruce unavailable ({why}); used the open-source backend instead")
    return OpenMMBackend()


def analyse(opts: Options) -> Context:
    """Steps that read but do not change the structure: input, selection, inventory, assessment."""
    log, checklist = ChangeLog(), Checklist()
    outdir = Path(opts.outdir or ".")
    inputs_dir = outdir / "input"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    src = sources.resolve(opts.source, inputs_dir, opts.offline)
    st = structure.load(src.path)
    predicted = {"yes": True, "no": False}.get(opts.predicted, structure.is_predicted(st, src.path))
    meta = structure.describe(st, src.path, predicted)
    pdb_id = src.pdb_id or (st.name.upper() if sources.is_pdb_id(st.name or "") and not predicted else None)
    validation = refinement = None
    if opts.rerefine:
        if opts.offline or not pdb_id or "X-RAY" not in meta.method:
            raise RuntimeError("--rerefine needs an X-ray entry with a PDB ID, and network access to download its data")
        refinement = rerefine.run(st, pdb_id, inputs_dir / "rerefine", log)
        meta.r_work, meta.r_free = refinement["final_r_work"], refinement["final_r_free"]
        # These, like the validation report, describe the deposited model.
        meta.dpi_blow = meta.dpi_cruickshank = None
        meta.extra.pop("esu_rfree", None)
    elif pdb_id and not opts.offline and not predicted:
        vpath = sources.fetch_validation(pdb_id, inputs_dir)
        if vpath:
            validation = sources.parse_validation(vpath)
            _fill_from_validation(meta, validation, log)
    report: dict = {"input": {"given": src.given, "path": str(src.path), "pdb_id": pdb_id, "sha256": src.sha256,
                              "downloaded": src.downloaded, "format": src.fmt,
                              "validation_report": bool(validation), "rerefinement": refinement},
                    "metadata": asdict(meta)}
    _log_settings(opts, log)
    _cross_check(opts, meta, log)

    sel = structure.select(st, opts.assembly, list(opts.chains) or None, log)
    anchor = _site_anchor(sel, opts, log)
    comps = components.inventory(sel, opts.ligand, extra_additives=opts.extra_additives,
                                 extra_cofactors=opts.extra_cofactors, anchor_xyz=anchor)
    if opts.copy_selection and not opts.chains:
        sel, comps, anchor = _select_copy(st, sel, comps, opts, log)
    via = Path(opts.config_path).name if opts.config_path else ""
    components.decide(comps, opts.waters, set(opts.keep), set(opts.remove), opts.near_cutoff,
                      water_distance=opts.water_distance, water_min_occupancy=opts.water_min_occupancy,
                      water_max_b=opts.water_max_b, keep_additives=opts.keep_additives,
                      discard_cofactors=opts.discard_cofactors, discard_ions=opts.discard_ions, source=via)
    lig_atoms = []
    lig_keys = {c.key for c in comps if c.is_ligand}
    for ch in sel[0]:
        for r in ch:
            if (ch.name, r.seqid.num, r.seqid.icode.strip(), r.name) in lig_keys:
                lig_atoms += [a for a in r if not a.is_hydrogen()]
    lig_xyz = coords(lig_atoms)
    if len(anchor):
        lig_xyz = np.vstack([lig_xyz, anchor]) if len(lig_xyz) else anchor

    _part_one(opts, meta, sel, comps, checklist, log)
    report["assessment"] = {"global": assess.assess_global(meta, checklist, log)}
    lig = next((c for c in comps if c.is_ligand), None)
    lig_smiles = opts.ligand_smiles or (sources.fetch_ccd_smiles(lig.resname, inputs_dir, opts.offline)
                                        if lig else None)
    report["assessment"]["local"] = assess.assess_local(
        st, sel, comps, meta, validation, checklist, log, opts.site_cutoff, opts.near_cutoff,
        opts.target_smiles, lig_smiles)
    report["components"] = [asdict(c) | {"label": c.label} for c in comps]
    return Context(opts, log, checklist, src, meta, st, sel, comps, lig_xyz, validation, report)


def _log_settings(opts, log) -> None:
    """Record where the settings came from; flag the ones that could not be honoured."""
    cfg = opts.extra.get("config")
    if not cfg:
        return
    counts: dict = {}
    for s in cfg["settings"]:
        counts[s["status"]] = counts.get(s["status"], 0) + 1
    order = ("applied", "overridden", "cross-check", "default", "not used", "not supported")
    summary = ", ".join(f"{counts[k]} {k}" for k in order if counts.get(k))
    log.kept(f"Settings read from {Path(cfg['path']).name}: {summary} (each field is listed in the JSON report)",
             ("I.3", "VII.8"))
    for w in cfg["warnings"]:
        log.review(w, ("VII.8",))
    for s in cfg["settings"]:
        if s["review"]:
            log.review(f"Setting {s['path']} = {s['value']!r} was not applied: {s['note'] or s['status']}", ("VII.8",))


_METHODS = {"xray": "X-RAY", "x-ray": "X-RAY", "neutron": "NEUTRON", "cryoem": "ELECTRON MICROSCOPY",
            "cryo-em": "ELECTRON MICROSCOPY", "em": "ELECTRON MICROSCOPY", "nmr": "NMR"}


def _cross_check(opts, meta, log) -> None:
    exp = (opts.expected_method or "").lower()
    if exp:
        if exp in ("predicted", "alphafold", "model", "af2", "af3"):
            ok = meta.predicted
        else:
            ok = _METHODS.get(exp, exp.upper()) in meta.method
        if not ok:
            log.review(f"Settings say the structure is {opts.expected_method!r}, but the file says "
                       f"{meta.method or 'nothing'}{' (predicted model)' if meta.predicted else ''}", ("II.1",))
    if opts.expected_resolution and meta.resolution and abs(opts.expected_resolution - meta.resolution) > 0.05:
        log.review(f"Settings give a resolution of {opts.expected_resolution:g} Å; the file says "
                   f"{meta.resolution:.2f} Å", ("II.2",))


def _site_anchor(sel, opts, log) -> np.ndarray:
    """Atoms of binding-site residues named in the settings (used with or instead of a ligand)."""
    if not opts.site_residues:
        return np.zeros((0, 3))
    atoms, found = [], []
    for chain, num, resname in opts.site_residues:
        res = next((r for ch in sel[0] if ch.name == chain for r in ch if r.seqid.num == num
                    and is_protein_residue(r)), None)
        if res is None:
            log.review(f"Binding-site residue {resname or '?'} {num} ({chain}) from the settings is not in the "
                       "selected structure; it was ignored", ("II.9",))
            continue
        if resname and res.name != resname:
            log.review(f"Binding-site residue {num} ({chain}) is {res.name} in the structure, not {resname} as in "
                       "the settings; the structure's residue was used", ("II.9",))
        atoms += [a for a in res if not a.is_hydrogen()]
        found.append(res_label(chain, res))
    if found:
        log.kept(f"Binding site defined from the settings: {', '.join(found)}", ("II.9",))
    return coords(atoms)


def _select_copy(st, sel, comps, opts, log):
    """Keep one copy from the asymmetric unit, chosen as the settings ask."""
    spec = opts.copy_selection
    chains = [ch.name for ch in sel[0] if any(is_protein_residue(r) for r in ch)]
    if len(chains) < 2:
        return sel, comps, _site_anchor(sel, opts, log)
    if spec.get("copy_id"):
        best, why = str(spec["copy_id"]), "named in the settings"
    elif spec.get("mode") == "first":
        best, why = chains[0], "first copy"
    else:
        ranking = components.rank_copies(sel, comps, tuple(spec.get("criteria") or ()), opts.site_cutoff)
        best = ranking[0]["chain"]
        crit = ", ".join(c.replace("_", " ") for c in spec.get("criteria") or ()) or "default order"
        detail = "; ".join(f"{r['chain']}: " + ", ".join(f"{k.replace('_', ' ')} {r[k]:.2f}" for k in
                                                         spec.get("criteria") or () if k in r) for r in ranking)
        why = f"ranked by {crit} ({detail})" if detail else f"ranked by {crit}"
    if best not in chains:
        raise ValueError(f"asymmetric_unit_copy.copy_id {best!r} is not a protein chain ({', '.join(chains)})")
    new = structure.select(st, opts.assembly, [best], log)
    log.changed(f"Chain {best} kept as the representative copy out of {', '.join(chains)}: {why}", ("I.2", "II.16"))
    anchor = _site_anchor(new, opts, log)
    comps = components.inventory(new, opts.ligand, extra_additives=opts.extra_additives,
                                 extra_cofactors=opts.extra_cofactors, anchor_xyz=anchor)
    return new, comps, anchor


def _fill_from_validation(meta, validation, log) -> None:
    """Use wwPDB validation values for metrics missing from the coordinate file."""
    glob = validation.get("global", {})
    for attr, tag in (("r_free", "PDB-Rfree"), ("r_work", "PDB-R"), ("resolution", "PDB-resolution")):
        if getattr(meta, attr) is None:
            try:
                value = float(glob.get(tag, ""))
            except ValueError:
                continue
            setattr(meta, attr, value)
            meta.extra.setdefault("from_validation_report", []).append(attr)


def _part_one(opts, meta, sel, comps, checklist, log) -> None:
    chains = []
    for ch in sel[0]:
        prot = [r for r in ch if is_protein_residue(r)]
        if prot:
            chains.append(f"{ch.name} ({len(prot)} residues modelled, {prot[0].seqid.num}–{prot[-1].seqid.num})")
    checklist.set("I.1", "REVIEW", "Modelled chains: " + "; ".join(chains) +
                  ". Compare boundaries, mutations and tags with the assay construct.")
    checklist.set("I.2", "REVIEW", "Assembly and chains as listed in the change log; confirm they form the "
                  "functional unit used in the experiment.")
    ph = opts.ph if opts.ph is not None else DEFAULT_PH
    cond = [f"pH {ph:g}" + ("" if not ph_assumed(opts) else " (assumed)")]
    if opts.salt_mM is not None:
        cond.append(f"salt {opts.salt_mM:g} mM")
    if opts.temperature is not None:
        cond.append(f"{opts.temperature:g} K")
    if ph_assumed(opts):
        checklist.set("I.3", "UNKNOWN", f"Assay pH not known; {ph:g} assumed for protonation. "
                      "Give the assay pH, salt and temperature.")
        log.review(f"Assay pH not known: protonation states assume pH {ph:g}; rerun with the assay pH if it "
                   "differs", ("I.3",))
    else:
        checklist.set("I.3", "PASS" if opts.salt_mM is not None else "REVIEW",
                      "Recorded: " + ", ".join(cond) + ("" if opts.salt_mM is not None else
                                                        "; salt not given (needed at solvation)."))
    judgement = [c for c in comps if c.kind in ("other_ligand", "cofactor", "glycan", "lipid")
                 or (c.kind == "excipient" and c.resname in AMBIGUOUS_EXCIPIENTS)]
    checklist.set("I.4", "REVIEW" if judgement else "PASS",
                  f"{len(comps)} non-polymer groups classified with a stated reason (see change log)" +
                  (f"; judgement needed for {', '.join(sorted({c.resname for c in judgement}))}." if judgement
                   else "."))
    text = (meta.title + " " + meta.extra.get("keywords", "")).upper()
    if any(c.kind == "lipid" for c in comps) or "MEMBRANE" in text:
        checklist.set("I.5", "REVIEW", "Membrane indicators found (lipids or 'membrane' in the entry): the system "
                      "needs a membrane, not bulk water.")
        log.review("Entry looks like a membrane protein: embed it in a membrane at system set-up", ("I.5",))
    else:
        checklist.set("I.5", "N/A", "No membrane indicators (lipids, 'membrane' in the title) found.")


# --------------------------------------------------------------------------

def run(opts: Options) -> dict:
    ctx = analyse(opts)
    log, checklist, comps = ctx.log, ctx.checklist, ctx.comps
    ph = opts.ph if opts.ph is not None else DEFAULT_PH
    lig_xyz = ctx.lig_xyz
    outdir = Path(opts.outdir)
    name = opts.name or (ctx.src.pdb_id or Path(ctx.src.path).name.split(".")[0])

    # ---- Part III: clean-up --------------------------------------------------
    work = ctx.sel.clone()
    n_heavy_in = structure.heavy_atom_count(work)
    n_res_in = structure.protein_residue_count(work)
    clean.strip_hydrogens(work, log)
    clean.normalise_variants(work, log)
    altlocs = clean.resolve_altlocs(work, lig_xyz, opts.site_cutoff, log, overrides=opts.altloc_overrides)
    clean.convert_modified(work, log)
    clean.apply_decisions(work, comps, opts.site_cutoff, log)
    trimmed = {}
    if ctx.meta.predicted:
        trimmed = structure.trim_low_confidence(work, opts.plddt_cutoff, log)
    clean.flag_nonstandard_polymer(work, lig_xyz, log)
    truncated = clean.triage_clashes(work, lig_xyz, log)
    work.setup_entities()

    backend = _choose_backend(opts.backend, log, flips=opts.flips)
    ends = clean.analyse_ends(work, trimmed, lig_xyz, opts.max_loop, opts.build_loops, log)
    _cap_policy(ends, opts, log)
    failed = build_loops(work, ends.gaps, log) if opts.build_loops else []
    for g in failed:
        ends.cap_c.add(g.before.key)
        ends.cap_n.add(g.after.key)
        log.review(f"Loop of {len(g.names)} residue(s) between {g.before.label} and {g.after.label} was not "
                   f"built ({g.reason}); both ends are capped instead", ("III.2",), distance=g.distance)
    order = {(ch.name, r.seqid.num, r.seqid.icode): (i, j) for i, ch in enumerate(work[0])
             for j, r in enumerate(ch)}

    # Ligand chemistry before hydrogens, so the optimiser sees the right ligand.
    protomer = opts.ligand_protonation
    if protomer == "auto":
        protomer = "openeye" if getattr(backend, "name", "") == "OpenEye Spruce" else "none"
    ligchem = ligand.assign_all(work, comps, outdir / "input", opts.offline, opts.ligand_smiles, protomer,
                                log, checklist)
    if opts.ligand_net_charge is not None:
        for lc in ligchem.values():
            if lc.is_ligand and lc.ok and lc.charge != opts.ligand_net_charge:
                log.review(f"{lc.label} has charge {lc.charge:+d} after protonation, but the settings give "
                           f"{opts.ligand_net_charge:+d}; check the ligand state", ("IV.3",), distance=0.0)

    before_atoms = {(ch.name, r.seqid.num, r.seqid.icode): {a.name for a in r} for ch in work[0] for r in ch
                    if is_protein_residue(r)}
    n_water = structure.count_waters(work)
    work = backend.complete_heavy_atoms(work, ends.real_c)
    _log_rebuilt(work, before_atoms, truncated, lig_xyz, opts.site_cutoff, backend.name, log, checklist)
    n_water = _log_water_loss(work, n_water, f"{backend.name} because they clashed with rebuilt side chains", log)
    work = backend.add_caps(work, ends)
    _log_water_loss(work, n_water, f"{backend.name} because they clashed with the new caps", log)
    placed = detect_caps(work) & ({k + ("N",) for k in ends.cap_n} | {k + ("C",) for k in ends.cap_c})
    clean.log_caps(ends, placed, opts.site_cutoff, opts.near_cutoff, log)
    _checklist_ends(ends, placed, checklist)

    # ---- protonation --------------------------------------------------------
    work.setup_entities()
    prop_pdb = outdir / "input" / f"{name}_propka_input.pdb"
    renumbered = protonation.write_protein_heavy(work, prop_pdb)
    moved = [v for k, v in renumbered.items() if k[1] != v[1]]
    if moved:
        labels = [f"{c}:{n}{i.strip()}" for c, n, i in moved]
        log.changed(f"{len(moved)} residue(s) sharing a number with another ({', '.join(labels[:6])}"
                    f"{'' if len(labels) <= 6 else ', …'}) were numbered afresh for PROPKA, which identifies a "
                    "residue by chain and number only; their own pKa values are used", ("III.7",), detail=labels)
    pkas, propka_version = {}, "not run"
    if opts.propka_enabled:
        try:
            pkas, propka_version = protonation.run_propka(prop_pdb, Path(opts.pka_file) if opts.pka_file else None,
                                                          renumbered)
            if opts.pka_file:
                log.added(f"PROPKA pKa report written to {opts.pka_file}", ("III.7", "VII.8"))
        except Exception as exc:  # PROPKA raises bare exceptions on odd inputs
            pkas, propka_version = {}, "failed"
            log.tool(f"PROPKA failed ({str(exc).splitlines()[0][:120]}); standard states used")
    else:
        log.review("PROPKA switched off in the settings: standard protonation states used for every residue",
                   ("III.7",))
    metal_keys = {c.key for c in comps if c.kind in ("metal", "ion") and c.decision == "keep"}
    states = protonation.decide(work, pkas, ph, metal_keys, lig_xyz, opts.pka_margin, opts.site_cutoff, log,
                                overrides=opts.residue_overrides or (), exclude=opts.titration_exclude or (),
                                his_ambiguous=opts.his_ambiguous)
    flippable = snapshot_flippable(work)
    raw = backend.add_hydrogens(work, states, ligchem, ph)
    for key, got, kept in getattr(backend, "overrides", []):
        s = states[key]
        log.review(f"{s.label}: {backend.name}'s hydrogen-bond optimisation preferred {got}, but "
                   f"{s.reason.split(';')[0]} gives a different charge state; {kept} used"
                   + (f", {s.dist:.1f} Å from the ligand" if s.dist != float("inf") else ""), ("III.7",),
                   distance=s.dist)
    states = getattr(backend, "final_states", states)
    for msg in backend.messages:
        log.tool(f"{backend.name}: {msg}")

    # ---- finalise -----------------------------------------------------------
    detected = detect_states(raw)
    flips = detect_flips(flippable, raw)
    normalise(raw, detected, opts.residue_names == "amber")
    final = order_and_segment(raw, order)
    _log_states(states, detected, flips, raw, lig_xyz, opts.site_cutoff, backend.name, ph, propka_version,
                log, checklist)

    # ---- Part V checks ------------------------------------------------------
    aliases = structure.pdb_aliases(final)
    for resname, alias in aliases.items():
        log.changed(f"Residue resname {resname} is written as {alias} in the PDB files, which allow only three "
                    f"characters; the mmCIF and SDF files keep {resname}", ("V.5",))
    text = pdb_text(final, ligchem)
    expected = {c.resname for c in comps if c.decision == "keep" and c.kind not in ("water",)} - FF_IONS
    expected |= {aliases.get(n, n) for n in expected}
    expected |= {r for r in modified_names(final)}
    ffres = validate.ff14sb_check(text, expected)
    clash_list = validate.clashes(text, lig_xyz)
    dups = validate.duplicates(final)
    charge = _net_charge(ffres, ligchem, comps)
    _log_validation(ffres, clash_list, dups, ligchem, comps, opts, log, checklist)

    # ---- outputs -----------------------------------------------------------
    outdir.mkdir(parents=True, exist_ok=True)
    paths = _write_outputs(outdir, name, final, text, ligchem, opts)
    param = _parametrize(final, ligchem, charge, opts, outdir, name, log, checklist)
    if opts.extra.get("config"):
        ctx.report["settings"] = opts.extra["config"]
    paths.update({k: Path(v) for k, v in (param or {}).get("paths", {}).items()})
    n_heavy_out = structure.heavy_atom_count(final)
    n_atoms_out = sum(1 for ch in final[0] for r in ch for _ in r)
    n_res_out = structure.protein_residue_count(final)
    versions = _versions(backend, propka_version)
    log.header = {
        "Atoms": f"{n_heavy_in:,} heavy atoms → {n_atoms_out:,} atoms ({n_heavy_out:,} heavy; hydrogens added)",
        "Protein residues": f"{n_res_in} → {n_res_out} (including caps and built loops)",
        "Net charge": f"not defined for the input (no hydrogens) → {charge['text']}"
                      + (f"; {int(round(param['system_charge'])):+d} after adding ions" if param and param.get("solvated")
                         else ""),
        "Inputs and tools": (f"{ctx.src.pdb_id + ' from RCSB' if ctx.src.downloaded else ctx.src.path.name}"
                             f" (sha256 {ctx.src.sha256[:12]}…); assay pH {ph:g}"
                             f"{'' if opts.ph is not None else ' (assumed)'}; {versions['backend']}; "
                             f"PROPKA {propka_version}; ff14SB/TIP3P template check (OpenMM)"),
    }
    _checklist_records(ctx, checklist, opts)
    title = f"{name}"
    (outdir / f"{name}_prep_log.md").write_text(log.render_markdown(title), encoding="utf-8")
    (outdir / f"{name}_checklist.md").write_text(checklist.render_markdown(title), encoding="utf-8")
    report = ctx.report | {
        "tool": {"name": "protein-spa", "version": __version__, "python": platform.python_version(),
                 "run_at": _dt.datetime.now().isoformat(timespec="seconds"), **versions},
        "options": {k: (str(v) if isinstance(v, Path) else v) for k, v in asdict(opts).items()},
        "altlocs": altlocs,
        "protonation": {f"{k[0]}:{k[1]}{k[2].strip()}": {"resname": s.resname, "target": s.state,
                                                          "detected": detected.get(k), "pka": s.pka,
                                                          "reason": s.reason}
                        for k, s in states.items()},
        "flips": [f"{c}:{n}{i.strip()} {r}" for c, n, i, r in flips],
        "ff14sb": ffres, "net_charge": charge, "clashes": clash_list, "duplicates": dups,
        "parametrization": param,
        "ligands": {lc.label: {"ok": lc.ok, "smiles_reference": lc.smiles_ref, "source": lc.source,
                               "charge": lc.charge, "protonation": lc.protomer_note, "problems": lc.problems}
                    for lc in ligchem.values()},
        "changelog": log.to_dict(), "checklist": checklist.to_dict(), "files": {k: str(v) for k, v in paths.items()},
    }
    dump_json(outdir / f"{name}_prep_report.json", report)
    paths["log"] = outdir / f"{name}_prep_log.md"
    paths["checklist"] = outdir / f"{name}_checklist.md"
    paths["report"] = outdir / f"{name}_prep_report.json"
    return {"paths": paths, "log": log, "checklist": checklist, "report": report}


def _parametrize(final, ligchem, charge, opts, outdir, name, log, checklist):
    """Run the OpenFF Interchange stage; failures are logged, never fatal to the preparation."""
    if not opts.parametrize:
        return None
    membrane = checklist.items.get("I.5", ("N/A", ""))[0] == "REVIEW"
    popts = opts  # Options is a ParamOptions
    if not charge.get("valid", True):
        log.review("Not parametrized: the ff14SB template check failed, so the net charge is unknown and the "
                   "ion counts would be wrong; fix the residues listed above first", ("V.1", "V.6"))
        checklist.set("V.6", "ACTION", "No parameters: the ff14SB template check failed.")
        return None
    if charge["unknown"]:
        log.review("Not parametrized: components without defined chemistry remain ("
                   + ", ".join(charge["unknown"]) + "); remove them or supply their chemistry", ("V.3",))
        checklist.set("V.6", "ACTION", "No parameters: components without defined chemistry remain.")
        return None
    try:
        return parametrize.run(final, ligchem, charge["total"], membrane, popts, outdir, name, log, checklist)
    except parametrize.ParametrizeError as exc:
        log.review(f"Not parametrized: {exc}", ("V.3", "V.6"))
        checklist.set("V.6", "ACTION", f"Not parametrized: {exc}")
    except Exception as exc:  # OpenFF raises many exception types; report rather than crash
        first = str(exc).strip().splitlines()[0][:240] if str(exc).strip() else type(exc).__name__
        log.review(f"Parametrization with OpenFF Interchange failed: {first}", ("V.6",))
        checklist.set("V.6", "ACTION", f"OpenFF Interchange failed: {first}")
    return None


def _cap_policy(ends, opts, log) -> None:
    """Apply cap_termini / cap_internal_truncations_only from the settings."""
    terminal = [g for g in ends.gaps if g.before is None or g.after is None]
    if not opts.cap_termini:
        if ends.cap_n or ends.cap_c:
            log.review(f"Capping switched off in the settings: {len(ends.cap_n) + len(ends.cap_c)} unresolved "
                       "end(s) keep a terminal charge that the real protein does not have", ("III.3",))
        ends.cap_n.clear()
        ends.cap_c.clear()
    elif opts.cap_internal_only and terminal:
        for g in terminal:
            if g.after is not None:
                ends.cap_n.discard(g.after.key)
            if g.before is not None:
                ends.cap_c.discard(g.before.key)
        log.review(f"Only internal chain breaks are capped (settings): {len(terminal)} truncated chain end(s) keep "
                   "a terminal charge", ("III.3",))


def _log_water_loss(st, before: int, why: str, log) -> int:
    after = structure.count_waters(st)
    if after < before:
        log.removed(f"{before - after} crystallographic water(s) deleted by {why}", ("VI.2",))
    return after


def modified_names(st) -> set:
    from .chem import STANDARD_AA
    return {r.name for ch in st[0] for r in ch if is_protein_residue(r) and r.name not in STANDARD_AA
            and r.name not in AMBER_VARIANTS}


def _log_rebuilt(st, before, truncated, lig_xyz, site_cutoff, tool, log, checklist) -> None:
    rebuilt_near, rebuilt_far = [], []
    for ch in st[0]:
        for r in ch:
            key = (ch.name, r.seqid.num, r.seqid.icode)
            if key not in before or not is_protein_residue(r):
                continue
            added = {a.name for a in r} - before[key]
            if not added:
                continue
            d = structure.min_distance(coords(r), lig_xyz)
            label = res_label(ch.name, r)
            what = "terminal oxygen" if added == {"OXT"} else f"{len(added)} missing atom(s)"
            if d <= site_cutoff:
                rebuilt_near.append((label, what, d, key in truncated))
            else:
                rebuilt_far.append(label)
    for label, what, d, was_truncated in rebuilt_near:
        why = "after removing an overlapping side chain" if was_truncated else ""
        log.added(f"{label}: {what} rebuilt by {tool} {why}, {d:.1f} Å from the ligand".replace("  ", " "),
                  ("III.1",), distance=d)
        log.review(f"{label} was rebuilt {d:.1f} Å from the ligand: check its rotamer against the ligand "
                   "contacts", ("III.1",), distance=d)
    if rebuilt_far:
        shown = ", ".join(rebuilt_far[:8]) + ("" if len(rebuilt_far) <= 8 else
                                              f" and {len(rebuilt_far) - 8} more (full list in the JSON report)")
        log.added(f"Missing side-chain atoms rebuilt by {tool} in {len(rebuilt_far)} residue(s) away from the "
                  f"site: {shown}", ("III.1",), detail=rebuilt_far)
    total = len(rebuilt_near) + len(rebuilt_far)
    checklist.set("III.1", "REVIEW" if rebuilt_near else "PASS",
                  f"{total} residue(s) completed by {tool}" + (
                      f"; {len(rebuilt_near)} within {site_cutoff:g} Å of the ligand need inspection." if rebuilt_near
                      else "; none near the ligand."))


def _checklist_ends(ends, placed, checklist) -> None:
    built = [g for g in ends.gaps if g.build]
    near_caps = [g for g in ends.gaps if not g.build and g.distance <= 8.0]
    status = "REVIEW" if built or near_caps else "PASS"
    checklist.set("III.2", status, f"{len(built)} loop(s) built (PDBFixer, no template); "
                  f"{len([g for g in ends.gaps if not g.build])} gap(s) or unresolved end(s) capped"
                  + (f"; {len(near_caps)} capped within 8 Å of the ligand." if near_caps else "."))
    wanted = {k + ("N",) for k in ends.cap_n} | {k + ("C",) for k in ends.cap_c}
    missing = wanted - placed
    checklist.set("III.3", "REVIEW" if missing else "PASS",
                  f"True termini identified from the deposited sequence and kept charged; {len(placed)} cap(s) "
                  "placed on unresolved ends" + (f"; {len(missing)} could not be capped." if missing else "."))


def _log_states(states, detected, flips, st, lig_xyz, site_cutoff, tool, ph, propka_version, log,
                checklist) -> None:
    labels = {(ch.name, r.seqid.num, r.seqid.icode): (res_label(ch.name, r).split(" ", 1)[1],
                                                       structure.min_distance(coords(r), lig_xyz))
              for ch in st[0] for r in ch}

    def lab(key, parent):
        rest, d = labels.get(key, (f"{key[1]} ({key[0]})", float("inf")))
        return f"{parent.title()} {rest}", d

    mismatches = []
    his = {"HID": [], "HIE": [], "HIP": []}
    for key, s in states.items():
        got = detected.get(key)
        if got is None:
            continue
        label, d = lab(key, s.resname)
        near = d <= site_cutoff
        requested = s.state == got or (s.state == "HIS" and got in ("HID", "HIE"))
        if got in ("ASH", "GLH", "LYN", "CYM", "HIP") or (got in ("HID", "HIE") and s.forced):
            log.changed(f"{label} is {STATE_WORDS.get(got, got)}: "
                        f"{s.reason if requested else 'set by ' + tool + ' (not the PROPKA state)'}"
                        + (f", {d:.1f} Å from the ligand" if d != float('inf') else ""),
                        ("III.7", "III.8") if "metal" in s.reason else ("III.7",), distance=d)
        elif got in ("HID", "HIE") and near:
            log.changed(f"{label} is {STATE_WORDS[got]}: tautomer chosen by {tool}'s hydrogen placement, "
                        f"{d:.1f} Å from the ligand", ("III.7",), distance=d)
            log.review(f"{label}, {d:.1f} Å from the ligand: confirm the {got} tautomer against the ligand "
                       "contacts", ("III.7",), distance=d)
        if got in his and not (near or got == "HIP" or s.forced):
            his[got].append(label)
        if not requested:
            mismatches.append((label, s.state if s.state != "HIS" else "neutral HIS", got, d))
    if any(his.values()):
        log.changed("Histidines away from the site: " + ", ".join(f"{len(v)} {k}" for k, v in his.items() if v)
                    + f" (neutral tautomers chosen by {tool})", ("III.7",),
                    detail=[f"{k}: {', '.join(v)}" for k, v in his.items() if v])
    for label, target, got, d in mismatches:
        log.review(f"{label}: requested {target} but the output has {got}; check this residue", ("III.7",),
                   distance=d)
    near_flips, far_flips = [], []
    for c, n, i, parent in flips:
        label, d = lab((c, n, i), parent)
        (near_flips if d <= site_cutoff else far_flips).append((label, d, parent))
    for label, d, parent in near_flips:
        what = "ring" if parent == "HIS" else "amide"
        log.changed(f"{label} {what} flipped 180° by {tool} to improve hydrogen bonding, {d:.1f} Å from the "
                    "ligand", ("III.5",), distance=d)
    if far_flips:
        log.changed(f"{len(far_flips)} Asn/Gln/His side chain(s) away from the site flipped 180° by {tool}: "
                    + ", ".join(x[0] for x in far_flips[:8]) + ("" if len(far_flips) <= 8 else " and more"),
                    ("III.5",), detail=[x[0] for x in far_flips])
    if "Spruce" in tool:
        checklist.set("III.5", "REVIEW", f"Asn/Gln/His orientations optimised by {tool}; {len(flips)} flipped "
                      f"({len(near_flips)} near the ligand). Judge site residues against the ligand contacts.")
    else:
        checklist.set("III.5", "REVIEW", "Asn/Gln/His orientations were not optimised by the open-source "
                      "backend: inspect those near the ligand.")
        log.review("Asn/Gln/His flips were not evaluated (open-source backend): inspect those near the ligand",
                   ("III.5",))
    n_ss = sum(1 for v in detected.values() if v == "CYX") // 2
    checklist.set("III.6", "PASS", f"{n_ss} disulfide bond(s) detected from SG–SG distances and kept.")
    counts = {}
    for v in detected.values():
        counts[v] = counts.get(v, 0) + 1
    nondefault = {k: v for k, v in counts.items() if k in ("ASH", "GLH", "HIP", "LYN", "CYM")}
    checklist.set("III.7", "REVIEW", f"States from PROPKA {propka_version} at pH {ph:g} (ligand not included); "
                  f"non-standard states: {nondefault or 'none'}. See the change log for uncertain residues.")
    checklist.set("III.9", "PASS", f"Hydrogens placed by {tool} to match the assigned states.")
    if mismatches:
        checklist.set("III.9", "REVIEW", f"{len(mismatches)} residue(s) differ from the requested state.")
    checklist.set("III.10", "REVIEW", "This is an automated tool: inspect the prepared site manually "
                  "before use ([1] §5.1.1, p. 16).")


def _net_charge(ffres, ligchem, comps) -> dict:
    parts = []
    total = 0.0
    if ffres.get("charge") is not None:
        total += ffres["charge"]
        parts.append(f"protein, water and ions {ffres['charge']:+.0f}")
    for lc in ligchem.values():
        if lc.ok:
            total += lc.charge
            parts.append(f"{lc.label} {lc.charge:+d}")
    unknown = [lc.label for lc in ligchem.values() if not lc.ok]
    for c in comps:
        if c.decision == "keep" and c.kind in ("metal", "ion") and c.resname not in FF_IONS:
            q = ION_CHARGE.get(c.resname)
            if q is None:
                unknown.append(c.label)
            else:
                total += q
                parts.append(f"{c.label} {q:+d}")
    text = f"{total:+.0f}"
    valid = ffres.get("charge") is not None
    if parts:
        text += f" ({'; '.join(parts)})"
    if unknown:
        text += f"; excludes {', '.join(unknown)} (no defined chemistry)"
    if not valid:
        text += "; protein charge unknown because the ff14SB check failed"
    return {"total": round(total, 3), "text": text, "unknown": unknown, "valid": valid}


def _log_validation(ffres, clash_list, dups, ligchem, comps, opts, log, checklist) -> None:
    if ffres["error"]:
        checklist.set("V.1", "ACTION", f"ff14SB template check failed: {ffres['error']}")
        log.review(f"ff14SB could not parameterise the protein: {ffres['error']}", ("V.1", "V.6"))
    elif ffres["unexpected"]:
        checklist.set("V.1", "ACTION", "Residues without ff14SB templates: " + ", ".join(ffres["unexpected"][:8]))
        log.review("Residues without ff14SB/TIP3P templates: " + ", ".join(ffres["unexpected"][:8]),
                   ("V.1", "V.6"))
    else:
        checklist.set("V.1", "PASS", "Every protein, cap, water and ion residue matched an ff14SB/TIP3P template "
                      f"in OpenMM; protein net charge {ffres['charge']:+.0f}.")
    skipped = ffres.get("skipped") or []
    if skipped:
        checklist.set("V.3", "REVIEW", "Need parameters outside ff14SB: " + ", ".join(skipped) + ".")
    else:
        checklist.set("V.3", "PASS", "No nonstandard components kept.")
    lig_ok = [lc for lc in ligchem.values() if lc.ok]
    checklist.set("V.2", "N/A", ("Ligand parameters are generated at system set-up; SDF files with bond orders "
                                 "and hydrogens are provided for " + ", ".join(lc.label for lc in lig_ok) + ".")
                  if lig_ok else "No ligand with defined chemistry.")
    checklist.set("V.4", "N/A", "Force-field combination is chosen at system set-up; the template check used "
                  "ff14SB with TIP3P.")
    if dups:
        checklist.set("V.5", "ACTION", f"Duplicate atoms: {', '.join(dups[:5])}.")
        log.review(f"Duplicate atom names after assembly: {', '.join(dups[:5])}", ("V.5",))
    else:
        checklist.set("V.5", "PASS", "Components assembled; chain and residue identifiers kept; no duplicate atoms.")
    checklist.set("V.6", "PASS" if ffres["ok"] else "ACTION",
                  ("ff14SB system built in OpenMM for protein, caps, water and ions; " if ffres["ok"] else
                   "ff14SB system could not be built; ") + f"{ffres['n_atoms']} atoms checked.")
    near = [c for c in clash_list if c["ligand_distance"] is not None and c["ligand_distance"] <= opts.site_cutoff]
    far = [c for c in clash_list if c not in near]
    for c in near[:10]:
        log.review(f"{c['a']} overlaps {c['b']} at {c['distance']:.2f} Å, {c['ligand_distance']:.1f} Å from the "
                   "ligand: minimise with restraints and inspect", ("III.9", "IV.6"), distance=c["ligand_distance"])
    if far:
        heavy = sum(1 for c in far if c["heavy"])
        log.review(f"{len(far)} close contact(s) away from the site ({heavy} between heavy atoms); worst: "
                   f"{far[0]['a']} – {far[0]['b']} at {far[0]['distance']:.2f} Å. Restrained minimisation "
                   "should relieve them", ("III.9", "VIII.1"), detail=[f"{c['a']} – {c['b']} {c['distance']}" for c in far])
    if clash_list:
        checklist.set("III.9", "REVIEW", f"{len(clash_list)} close contact(s) remain ({len(near)} near the ligand); "
                      "see the change log.")
    lig = [c for c in comps if c.is_ligand]
    if lig:
        checklist.set("IV.4", "PASS", "Experimental ligand pose kept unchanged"
                      + (" after re-refinement." if opts.rerefine else "."))
        checklist.set("IV.5", "REVIEW", "Ligand rotamers and ring orientations were not re-examined.")
        checklist.set("IV.6", "REVIEW" if near else "PASS",
                      f"{len(near)} close contact(s) within {opts.site_cutoff:g} Å of the ligand; hydrogen bonds and "
                      "salt bridges still need visual inspection.")
        waters_near = [c for c in comps if c.kind == "water" and c.decision == "keep" and c.dist is not None
                       and c.dist < 2.2]
        checklist.set("IV.7", "REVIEW" if waters_near else "PASS",
                      f"{len(waters_near)} kept water(s) closer than 2.2 Å to the ligand." if waters_near
                      else "No kept water overlaps the ligand (all ≥ 2.2 Å).")


def _checklist_records(ctx, checklist, opts) -> None:
    waters = [c for c in ctx.comps if c.kind == "water"]
    kept = [c for c in waters if c.decision == "keep"]
    ions = [c for c in ctx.comps if c.kind in ("ion", "metal")]
    if opts.waters == "all":
        checklist.set("VI.2", "PASS", f"All {len(kept)} crystallographic waters and {len(ions)} ion(s) kept for "
                      "solvation.")
    else:
        checklist.set("VI.2", "REVIEW", f"{len(waters) - len(kept)} crystallographic water(s) removed "
                      f"(--waters {opts.waters}); [1] recommends keeping them.")
    metals = [c for c in ctx.comps if c.kind == "metal" and c.decision == "keep"]
    checklist.set("III.8", "REVIEW" if metals else "UNKNOWN",
                  ("Metal site(s): " + ", ".join(c.label for c in metals) + "; coordination and parameters need "
                   "review.") if metals else "No metals kept; catalytic residues are not identified automatically.")
    checklist.set("III.4", "REVIEW" if any(e.section == "review" and "III.4" in e.items for e in ctx.log.entries)
                  else "PASS", "Alternate locations resolved by highest occupancy (see change log).")
    checklist.set("VII.8", "PASS", "JSON report records the input checksum, options, software versions and every "
                  "decision.")


def _versions(backend, propka_version) -> dict:
    import openmm
    out = {"backend": getattr(backend, "version", backend.name), "propka": propka_version,
           "openmm": openmm.__version__, "gemmi": gemmi.__version__}
    try:
        import rdkit
        out["rdkit"] = rdkit.__version__
    except ImportError:
        pass
    from importlib.metadata import PackageNotFoundError, version
    for pkg in ("pdbfixer", "openeye-toolkits"):
        try:
            out[pkg] = version(pkg)
        except PackageNotFoundError:
            pass
    return out


def _write_outputs(outdir: Path, name: str, final, text: str, ligchem: dict, opts) -> dict:
    paths = {}
    paths["complex_pdb"] = outdir / f"{name}_prepared.pdb"
    paths["complex_pdb"].write_text(text, encoding="utf-8")
    cif = final.clone()
    cif.setup_entities()
    paths["complex_cif"] = outdir / f"{name}_prepared.cif"
    cif.make_mmcif_document().write_file(str(paths["complex_cif"]))
    protein = subset(final, lambda c, r: is_protein_residue(r) or r.name in CAPS)
    protein = order_and_segment(protein, None)
    paths["protein_pdb"] = outdir / f"{name}_protein.pdb"
    paths["protein_pdb"].write_text(pdb_text(protein, {}), encoding="utf-8")
    for lc in ligchem.values():
        if lc.ok:
            chain, num, icode, resname = lc.key
            p = outdir / f"{name}_{resname}_{chain}{num}{icode}.sdf"
            ligand.write_sdf(lc, p)
            paths[f"sdf_{resname}_{chain}{num}{icode}"] = p
    return paths
