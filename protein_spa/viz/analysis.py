"""Early trajectory sanity checks: backbone RMSD, radius of gyration, per-residue RMSF.

These are the quantities the checklist (Part VIII) asks you to watch during the
first equilibration (stability of the fold, drift, distortion near repaired
regions). They describe behaviour; they do not diagnose its cause. A rising
RMSD may come from a preparation error, weak binding, a real conformational
change, or insufficient sampling.

The trajectory is streamed in chunks (mdtraj.iterload), so long runs fit in memory.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from protein_spa.viz._util import default_output_dir, error, now_iso, sanitize_name, write_json


def analyze_trajectory(structure_file: str, trajectory_file: str, align_selection: str = "backbone",
                       rmsf_selection: str = "name CA", stride: int = 1, chunk: int = 200,
                       output_dir: str | None = None, output_name: str | None = None,
                       timestep_ps: float | None = None) -> dict:
    """Backbone RMSD to frame 0, radius of gyration and per-residue RMSF for a DCD/XTC.

    Selections use MDTraj syntax. Frames are superposed on align_selection of
    the first frame before RMSF. Writes a CSV per series, a PNG with three
    panels, and a JSON summary; returns the series for plotting.
    """
    import mdtraj as md

    top_path, traj_path = Path(structure_file).expanduser(), Path(trajectory_file).expanduser()
    for p, what in ((top_path, "structure"), (traj_path, "trajectory")):
        if not p.is_file():
            return error(f"{what}_not_found", f"No such {what} file: {p}")
    try:
        top = md.load_topology(str(top_path))
        align = top.select(align_selection)
        rmsf_atoms = top.select(rmsf_selection)
        protein = top.select("protein")
    except Exception as exc:  # noqa: BLE001 - mdtraj raises many types for bad selections
        return error("analysis_selection_invalid", str(exc))
    if len(align) < 3:
        return error("analysis_selection_empty", f"align_selection {align_selection!r} matched {len(align)} atoms")
    if len(rmsf_atoms) == 0:
        return error("analysis_selection_empty", f"rmsf_selection {rmsf_selection!r} matched no atoms")
    rg_atoms = protein if len(protein) else align
    # A chain that drifts across the periodic box looks like a huge motion. Put every molecule back
    # beside the protein first, or RMSD and Rg measure the box, not the structure.
    anchors = protein_molecules(top, protein)
    reference = None
    rmsd, rg, times = [], [], []
    total = sumsq = None
    n = 0
    try:
        for part in md.iterload(str(traj_path), top=top, chunk=chunk, stride=stride):
            if anchors and part.unitcell_vectors is not None:
                part.image_molecules(inplace=True, anchor_molecules=anchors)
            if reference is None:
                reference = part[0]
            part.superpose(reference, atom_indices=align)
            rmsd.append(md.rmsd(part, reference, atom_indices=align, precentered=False) * 10.0)
            rg.append(md.compute_rg(part.atom_slice(rg_atoms)) * 10.0)
            times.append(part.time)
            xyz = part.xyz[:, rmsf_atoms, :].astype(np.float64) * 10.0
            total = xyz.sum(axis=0) if total is None else total + xyz.sum(axis=0)
            sumsq = (xyz ** 2).sum(axis=0) if sumsq is None else sumsq + (xyz ** 2).sum(axis=0)
            n += len(xyz)
    except Exception as exc:  # noqa: BLE001
        return error("analysis_trajectory_unreadable", f"{type(exc).__name__}: {exc}",
                     hints=["The trajectory must match the structure atom for atom."])
    if n == 0:
        return error("analysis_no_frames", "The trajectory has no frames")
    rmsd, rg = np.concatenate(rmsd), np.concatenate(rg)
    frames = np.arange(len(rmsd)) * stride
    time_ps = frames * timestep_ps if timestep_ps else None
    mean = total / n
    rmsf = np.sqrt(np.clip((sumsq / n - mean ** 2).sum(axis=1), 0, None))
    residues = [top.atom(int(i)).residue for i in rmsf_atoms]
    labels = [f"{r.chain.chain_id or r.chain.index}/{r.name}{r.resSeq}" for r in residues]

    out_dir = Path(output_dir).expanduser().resolve() if output_dir else default_output_dir("analysis")
    out_dir.mkdir(parents=True, exist_ok=True)
    base = sanitize_name(output_name or traj_path.stem)
    ts_csv, rmsf_csv = out_dir / f"{base}.timeseries.csv", out_dir / f"{base}.rmsf.csv"
    with ts_csv.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["frame", "time_ps", "rmsd_A", "rg_A"])
        for k in range(len(rmsd)):
            w.writerow([int(frames[k]), "" if time_ps is None else f"{time_ps[k]:.3f}", f"{rmsd[k]:.4f}", f"{rg[k]:.4f}"])
    with rmsf_csv.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["atom_index", "residue", "rmsf_A"])
        for i, label, value in zip(rmsf_atoms, labels, rmsf):
            w.writerow([int(i), label, f"{value:.4f}"])
    png = out_dir / f"{base}.analysis.png"
    _plot(png, frames if time_ps is None else time_ps, "frame" if time_ps is None else "time (ps)", rmsd, rg, rmsf,
          f"{top_path.name} + {traj_path.name}")
    summary = {
        "created_at": now_iso(), "structure_file": str(top_path.resolve()), "trajectory_file": str(traj_path.resolve()),
        "frames": int(len(rmsd)), "stride": stride, "align_selection": align_selection,
        "imaged": bool(anchors),
        "rmsf_selection": rmsf_selection,
        "rmsd_A": {"final": round(float(rmsd[-1]), 3), "max": round(float(rmsd.max()), 3),
                   "mean_last_half": round(float(rmsd[len(rmsd) // 2:].mean()), 3)},
        "rg_A": {"first": round(float(rg[0]), 3), "last": round(float(rg[-1]), 3),
                 "change": round(float(rg[-1] - rg[0]), 3)},
        "rmsf_A": {"mean": round(float(rmsf.mean()), 3), "max": round(float(rmsf.max()), 3),
                   "top5": [{"residue": labels[k], "rmsf": round(float(rmsf[k]), 3)} for k in np.argsort(rmsf)[::-1][:5]]},
        "files": {"timeseries_csv": str(ts_csv), "rmsf_csv": str(rmsf_csv), "plot_png": str(png)},
        "interpretation": "Behaviour only. Drift or high RMSF near rebuilt loops, caps or the binding site is a "
                          "reason to re-inspect preparation, not proof of an error.",
    }
    write_json(out_dir / f"{base}.analysis.json", summary)
    return {"success": True, **summary,
            "series": {"frame": frames.tolist(), "time_ps": None if time_ps is None else time_ps.tolist(),
                       "rmsd": np.round(rmsd, 4).tolist(), "rg": np.round(rg, 4).tolist(),
                       "rmsf": np.round(rmsf, 4).tolist(), "rmsf_atoms": [int(i) for i in rmsf_atoms],
                       "rmsf_labels": labels}}


def protein_molecules(top, protein_atoms) -> list:
    """Whole molecules that contain protein, as mdtraj's image_molecules wants its anchors."""
    if not len(protein_atoms):
        return []
    wanted = set(int(i) for i in protein_atoms)
    return [m for m in top.find_molecules() if any(a.index in wanted for a in m)]


def _plot(path: Path, x, xlabel, rmsd, rg, rmsf, title):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 1, figsize=(7.5, 7.5))
    axes[0].plot(x, rmsd, color="#1f5fa8")
    axes[0].set_ylabel("backbone RMSD (Å)")
    axes[1].plot(x, rg, color="#7a4fa0")
    axes[1].set_ylabel("Rg (Å)")
    axes[1].set_xlabel(xlabel)
    axes[2].plot(np.arange(len(rmsf)), rmsf, color="#c0392b")
    axes[2].set_ylabel("RMSF (Å)")
    axes[2].set_xlabel("residue (selection order)")
    for ax in axes:
        ax.grid(alpha=0.3)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)
