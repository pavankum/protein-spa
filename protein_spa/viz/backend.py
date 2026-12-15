"""One operation layer behind every front end (local GUI, MCP App, CLI).

A *session* is one opened structure (+ trajectory): its StructureView, the raw
triage (source-file atom indices) and the same triage mapped to displayed atoms.
Operations take and return JSON-ready dicts; errors come back in the shared
``{"success": false, ...}`` shape instead of being raised.

Paths are confined: structures may only be opened from the configured roots,
and generated files are only served from the output root.
"""

from __future__ import annotations

import base64
import os
import re
import secrets
import threading
import urllib.error
import urllib.request
from collections import OrderedDict
from pathlib import Path

from protein_spa.viz import __version__
from protein_spa.viz._util import MOLSTAR_VERSION, error

STRUCTURE_SUFFIXES = {".pdb", ".ent"}
TRAJECTORY_SUFFIXES = {".dcd"}
MAX_UPLOAD = 200_000_000
SERVED_SUFFIXES = {".png": "image/png", ".json": "application/json", ".csv": "text/csv",
                   ".html": "text/html; charset=utf-8"}
PDB_ID = re.compile(r"^[0-9][A-Za-z0-9]{3}$")


class Session:
    def __init__(self, sid, view, triage):
        self.sid, self.view, self.triage = sid, view, triage
        self.annotated = view.annotate(triage)
        self.lock = threading.Lock()

    def payload(self) -> dict:
        info = self.view.info()
        info["default_color"] = "plddt" if (self.triage.get("confidence") or {}).get("kind") == "plddt" else "chain"
        return {"success": True, "session": self.sid, "info": info, "triage": self.annotated}


class Backend:
    def __init__(self, roots=None, output_root=None, initial: dict | None = None, max_sessions: int = 8):
        out = output_root or os.environ.get("SPA_VIZ_OUTPUT") or Path.cwd() / "spa_viz_output"
        self.output_root = Path(out).expanduser().resolve()
        self.output_root.mkdir(parents=True, exist_ok=True)
        self.roots = [Path(r).expanduser().resolve() for r in (roots or [Path.cwd()])]
        if not any(self._under(self.output_root, r) for r in self.roots):
            self.roots.append(self.output_root)
        self.initial = initial
        self.max_sessions = max_sessions
        self.sessions: OrderedDict[str, Session] = OrderedDict()
        self._lock = threading.Lock()

    # ------------------------------------------------------------------ helpers
    @staticmethod
    def _under(path: Path, root: Path) -> bool:
        return path == root or root in path.parents

    def _readable(self, value, suffixes, what) -> Path:
        if not value or not isinstance(value, str):
            raise ValueError(f"{what} is required")
        path = Path(value).expanduser().resolve()
        if not any(self._under(path, r) for r in self.roots):
            raise PermissionError(f"{path} is outside the allowed folders ({', '.join(map(str, self.roots))})")
        if not path.is_file():
            raise FileNotFoundError(f"No such file: {path}")
        if suffixes and path.suffix.lower() not in suffixes:
            raise ValueError(f"{what} must be one of {sorted(suffixes)}")
        return path

    def output_file(self, value) -> tuple[Path, str]:
        """A generated file under the output root, with its MIME type."""
        path = Path(str(value)).expanduser().resolve()
        if not self._under(path, self.output_root) or not path.is_file():
            raise PermissionError("Only generated files under the output folder can be read")
        mime = SERVED_SUFFIXES.get(path.suffix.lower())
        if not mime:
            raise PermissionError(f"Files of type {path.suffix} are not served")
        return path, mime

    def save_upload(self, name: str, data: bytes) -> dict:
        """Store a file the user picked in the browser, so any structure can be opened.

        Uploads land in ``<output>/uploads``, which is always one of the allowed
        roots, so the normal ``open`` path can read them afterwards.
        """
        from protein_spa.viz._util import sanitize_name

        if len(data) > MAX_UPLOAD:
            raise ValueError(f"The file is larger than {MAX_UPLOAD // 1_000_000} MB")
        if not data:
            raise ValueError("The file is empty")
        stem = Path(str(name or "")).name
        suffix = Path(stem).suffix.lower()
        kind = "structure" if suffix in STRUCTURE_SUFFIXES else "traj" if suffix in TRAJECTORY_SUFFIXES else None
        if kind is None:
            allowed = ", ".join(sorted(STRUCTURE_SUFFIXES | TRAJECTORY_SUFFIXES))
            raise ValueError(f"{stem or 'The file'} is not a kind this viewer reads ({allowed})")
        safe = f"{sanitize_name(Path(stem).stem)}{suffix}"
        target = self.out("uploads") / safe
        if target.exists() and target.read_bytes() != data:
            for n in range(1, 1000):
                candidate = target.with_name(f"{Path(safe).stem}-{n}{suffix}")
                if not candidate.exists() or candidate.read_bytes() == data:
                    target = candidate
                    break
        target.write_bytes(data)
        return {"success": True, "path": str(target), "name": target.name, "kind": kind,
                "bytes": len(data)}

    def session(self, sid) -> Session:
        with self._lock:
            s = self.sessions.get(sid)
            if s is None:
                raise KeyError("Unknown or expired session; open the structure again")
            self.sessions.move_to_end(sid)
            return s

    def out(self, kind: str) -> Path:
        path = self.output_root / kind
        path.mkdir(parents=True, exist_ok=True)
        return path

    # ------------------------------------------------------------------ dispatch
    def handle(self, op: str, args: dict | None) -> dict:
        args = args or {}
        method = getattr(self, f"op_{op}", None) if re.fullmatch(r"[a-z_]+", op or "") else None
        if method is None:
            return error("unknown_operation", f"Unknown operation {op!r}")
        try:
            return method(**args)
        except TypeError as exc:
            return error("bad_arguments", str(exc))
        except PermissionError as exc:
            return error("not_allowed", str(exc))
        except (KeyError, FileNotFoundError, ValueError) as exc:
            return error("request_failed", str(exc.args[0]) if exc.args else type(exc).__name__)
        except Exception as exc:  # noqa: BLE001 - report, do not crash the server
            return error("internal_error", f"{type(exc).__name__}: {exc}")

    # ------------------------------------------------------------------ operations
    def op_config(self) -> dict:
        from protein_spa.viz.review import DEFAULT_CHECKS

        return {"success": True, "version": __version__, "molstar": MOLSTAR_VERSION,
                "start_dir": str(self.roots[0]), "roots": [str(r) for r in self.roots],
                "output_root": str(self.output_root), "review_checks": DEFAULT_CHECKS, "initial": self.initial}

    def op_browse(self, path: str | None = None) -> dict:
        target = Path(path).expanduser().resolve() if path else self.roots[0]
        if not any(self._under(target, r) for r in self.roots):
            raise PermissionError(f"{target} is outside the allowed folders")
        if not target.is_dir():
            raise FileNotFoundError(f"Not a folder: {target}")
        entries = []
        for child in sorted(target.iterdir(), key=lambda p: (not p.is_dir(), p.name.lower())):
            if child.name.startswith("."):
                continue
            suffix = child.suffix.lower()
            kind = ("dir" if child.is_dir() else "structure" if suffix in STRUCTURE_SUFFIXES
                    else "traj" if suffix in TRAJECTORY_SUFFIXES else None)
            if kind:
                entries.append({"name": child.name, "path": str(child), "kind": kind})
            if len(entries) >= 500:
                break
        parent = target.parent if any(self._under(target.parent, r) for r in self.roots) and target not in self.roots else None
        return {"success": True, "path": str(target), "parent": str(parent) if parent else None, "entries": entries}

    def op_open(self, structure_file: str, trajectory_file: str | None = None, hide_solvent: bool | None = None,
                wrap: bool | None = None, superpose: bool = False, max_frames: int = 500) -> dict:
        from protein_spa.viz.triage import triage_structure
        from protein_spa.viz.view import StructureView

        pdb = self._readable(structure_file, STRUCTURE_SUFFIXES, "structure_file")
        dcd = self._readable(trajectory_file, TRAJECTORY_SUFFIXES, "trajectory_file") if trajectory_file else None
        view = StructureView(str(pdb), str(dcd) if dcd else None, hide_solvent=hide_solvent,
                             wrap=wrap, superpose=superpose, max_frames=int(max_frames))
        triage = triage_structure(str(pdb))
        sid = secrets.token_hex(8)
        session = Session(sid, view, triage)
        with self._lock:
            self.sessions[sid] = session
            while len(self.sessions) > self.max_sessions:
                self.sessions.popitem(last=False)
        return session.payload()

    def op_session(self, sid: str) -> dict:
        return self.session(sid).payload()

    def op_fetch(self, pdb_id: str) -> dict:
        pdb_id = (pdb_id or "").strip().upper()
        if not PDB_ID.match(pdb_id):
            raise ValueError("A PDB ID is four characters starting with a digit, e.g. 1UBQ")
        target = self.out("downloads") / f"{pdb_id}.pdb"
        if not target.is_file():
            url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
            request = urllib.request.Request(url, headers={"User-Agent": f"spa_viz/{__version__}"})
            try:
                with urllib.request.urlopen(request, timeout=60) as response:
                    data = response.read(200_000_000)
            except urllib.error.HTTPError as exc:
                hint = " (very large entries exist only as mmCIF, which this viewer does not read)" if exc.code == 404 else ""
                raise ValueError(f"RCSB returned HTTP {exc.code} for {pdb_id}{hint}") from None
            except urllib.error.URLError as exc:
                raise ValueError(f"Could not reach RCSB: {exc.reason}") from None
            tmp = target.with_suffix(".part")
            tmp.write_bytes(data)
            tmp.replace(target)
        return {"success": True, "pdb_id": pdb_id, "path": str(target)}

    def op_structure(self, sid: str) -> dict:
        return {"success": True, "pdb": self.session(sid).view.pdb_text}

    def frame_bytes(self, sid: str, index: int) -> bytes:
        s = self.session(sid)
        with s.lock:
            return s.view.frame_bytes(int(index))

    def op_frame(self, sid: str, index: int) -> dict:
        return {"success": True, "index": int(index), "data": base64.b64encode(self.frame_bytes(sid, index)).decode()}

    def op_residue(self, sid: str, atom: int) -> dict:
        return {"success": True, **self.session(sid).view.residue(int(atom))}

    def op_preview(self, sid: str, style: str = "overview", views=None, finding_id: str | None = None,
                   width: int = 1200, height: int = 900) -> dict:
        from protein_spa.viz.preview import render_structure_preview

        s = self.session(sid)
        atoms = None
        if finding_id:
            match = [f for f in s.triage.get("findings", []) if f["id"] == finding_id]
            if not match:
                raise KeyError(f"No finding {finding_id}")
            atoms = match[0]["atoms"]
        return render_structure_preview(str(s.view.pdb), style=style, views=views or ["front"], atoms=atoms,
                                        output_dir=str(self.out("previews")), width=int(width), height=int(height),
                                        finding_id=finding_id)

    def op_review(self, sid: str, image_path: str | None = None, **fields) -> dict:
        from protein_spa.viz.review import register_visual_review

        s = self.session(sid)
        image = str(self.output_file(image_path)[0]) if image_path else None
        return register_visual_review(image, structure_file=str(s.view.pdb), output_dir=str(self.out("reviews")), **fields)

    def op_reviews(self, sid: str) -> dict:
        from protein_spa.viz.review import list_visual_reviews

        return list_visual_reviews(str(self.out("reviews")), structure_file=str(self.session(sid).view.pdb))

    def op_analysis(self, sid: str, align_selection: str = "backbone", rmsf_selection: str = "name CA") -> dict:
        from protein_spa.viz.analysis import analyze_trajectory

        s = self.session(sid)
        if not s.view.dcd:
            raise ValueError("This session has no trajectory")
        return analyze_trajectory(str(s.view.pdb), str(s.view.dcd), align_selection=align_selection,
                                  rmsf_selection=rmsf_selection, output_dir=str(self.out("analysis")))

    def op_export(self, sid: str, max_frames: int = 200, max_bytes: int = 8_000_000, title: str | None = None) -> dict:
        from protein_spa.viz.export import export_viewer_page

        s = self.session(sid)
        with s.lock:
            return export_viewer_page(str(s.view.pdb), output_dir=str(self.out("exports")), title=title,
                                      max_frames=int(max_frames), max_bytes=int(max_bytes), view=s.view, triage=s.triage)

    def op_file(self, path: str, sid: str | None = None) -> dict:
        target, mime = self.output_file(path)
        if target.stat().st_size > 20_000_000:
            raise ValueError("File too large to send through the host")
        return {"success": True, "mime": mime.split(";")[0], "data": base64.b64encode(target.read_bytes()).decode()}
