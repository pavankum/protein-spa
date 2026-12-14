"""MCP server: structure-review tools for agents, plus the viewer as an MCP App.

Agent tools return compact JSON (and images for previews). ``show_structure``
opens the interactive viewer inline in hosts that render MCP Apps
(``ui://protein-spa/viewer.html``); ``open_gui`` gives a localhost URL for
every other client. ``viewer_rpc`` is the viewer's private channel back to the
server and is hidden from the model where the host supports that.
"""

from __future__ import annotations

import base64
import io
import json
import os
import sys
from pathlib import Path

import anyio

from protein_spa.viz import __version__
from protein_spa.viz.backend import Backend
from protein_spa.viz.pages import render_page

UI_URI = "ui://protein-spa/viewer.html"
UI_MIME = "text/html;profile=mcp-app"
UI_META = {"ui": {"csp": {"resourceDomains": ["https://cdn.jsdelivr.net"], "connectDomains": []}, "prefersBorder": True}}

INSTRUCTIONS = """\
protein-spa structure review. Typical loop for protein preparation:
1. triage_structure(file) -> findings (gaps, missing atoms, altlocs, clashes, metal sites, low pLDDT ...),
   each with an id, checklist item (Hahn/Mey/Braun) and provenance tag.
2. render_structure_preview(file, finding_id=...) -> PNG of one finding (or style=overview/confidence/system_box);
   look at it, then record what you saw with register_visual_review. Pictures cannot show protonation or parameters.
3. analyze_trajectory(top, dcd) after the first equilibration (RMSD/Rg/RMSF).
4. show_structure (inline viewer, MCP App hosts) or open_gui (browser URL) for interactive inspection;
   export_viewer_page for a shareable single HTML file.
Findings are prompts to inspect, not diagnoses; do not change a structure without telling the user why."""

SEVERITY_ORDER = {"action": 0, "review": 1, "info": 2}


def _schema(properties: dict, required=()) -> dict:
    return {"type": "object", "properties": properties, "required": list(required), "additionalProperties": False}


S = {"type": "string"}
FILE = {"type": "string", "description": "Path to a .pdb/.ent file"}
TRAJ = {"type": "string", "description": "Path to a .dcd trajectory matching the structure atom for atom"}


def tool_specs():
    from mcp import types

    from protein_spa.viz.preview import STYLES, VIEWS
    from protein_spa.viz.review import REVIEWERS, VERDICTS

    ro = types.ToolAnnotations(readOnlyHint=True, openWorldHint=False)
    writes = types.ToolAnnotations(readOnlyHint=False, destructiveHint=False, idempotentHint=False, openWorldHint=False)
    return [
        types.Tool(name="triage_structure", annotations=ro,
                   description="Scan a PDB file for preparation issues (chain gaps, missing heavy atoms, alternate "
                               "locations, partial occupancy, ligands/lipids/ions, clashes, metal sites and empty "
                               "Cys/His clusters, disulfides, low pLDDT/high B-factor). Returns a summary and "
                               "findings ordered by severity (action > review > info), each with a checklist ID "
                               "and provenance tag.",
                   inputSchema=_schema({"structure_file": FILE,
                                        "max_findings": {"type": "integer", "minimum": 1, "default": 60},
                                        "include_atoms": {"type": "boolean", "default": False,
                                                          "description": "Include 0-based atom indices per finding"}},
                                       ["structure_file"])),
        types.Tool(name="render_structure_preview", annotations=writes,
                   description="Render PNG preview(s) with headless PyMOL and return them as images. Styles: "
                               f"{', '.join(STYLES)}. Give finding_id (from triage_structure) to zoom on one finding. "
                               "Record what you see with register_visual_review.",
                   inputSchema=_schema({"structure_file": FILE, "style": {"type": "string", "enum": list(STYLES)},
                                        "views": {"type": "array", "items": {"type": "string", "enum": list(VIEWS)}},
                                        "finding_id": S,
                                        "atoms": {"type": "array", "items": {"type": "integer", "minimum": 0}},
                                        "width": {"type": "integer", "default": 1000},
                                        "height": {"type": "integer", "default": 750},
                                        "return_images": {"type": "boolean", "default": True},
                                        "output_dir": S}, ["structure_file"])),
        types.Tool(name="register_visual_review", annotations=writes,
                   description="Save a JSON record of a visual review of a preview image (SHA-256 pinned). "
                               "checks: {name: pass|fail|unclear|not_checked} for framing, components, flagged_site, "
                               "ligand_pose, termini_and_gaps, solvent_box. A failed check or a needs_attention/"
                               "blocked verdict means: ask the user before continuing.",
                   inputSchema=_schema({"image_path": S, "verdict": {"type": "string", "enum": list(VERDICTS)},
                                        "reviewer": {"type": "string", "enum": list(REVIEWERS)},
                                        "reviewer_model": S, "summary": S,
                                        "checks": {"type": "object", "additionalProperties": {"type": "string"}},
                                        "findings": {"type": "array", "items": S},
                                        "structure_file": S, "triage_finding_id": S, "output_dir": S},
                                       ["verdict", "reviewer"])),
        types.Tool(name="list_visual_reviews", annotations=ro,
                   description="List saved visual reviews (newest first), optionally for one structure.",
                   inputSchema=_schema({"structure_file": S, "output_dir": S})),
        types.Tool(name="analyze_trajectory", annotations=writes,
                   description="Backbone RMSD to frame 0, radius of gyration and per-residue RMSF for a DCD. "
                               "Writes CSV + PNG; returns summary numbers and the top RMSF residues.",
                   inputSchema=_schema({"structure_file": FILE, "trajectory_file": TRAJ,
                                        "align_selection": {"type": "string", "default": "backbone"},
                                        "rmsf_selection": {"type": "string", "default": "name CA"},
                                        "stride": {"type": "integer", "minimum": 1, "default": 1},
                                        "timestep_ps": {"type": "number"}, "output_dir": S},
                                       ["structure_file", "trajectory_file"])),
        types.Tool(name="export_viewer_page", annotations=writes,
                   description="Write one self-contained HTML viewer (structure, sampled frames, triage findings; "
                               "Mol* from jsDelivr). Frames are dropped to stay under max_bytes.",
                   inputSchema=_schema({"structure_file": FILE, "trajectory_file": TRAJ,
                                        "max_frames": {"type": "integer", "minimum": 1, "default": 200},
                                        "max_bytes": {"type": "integer", "minimum": 100000, "default": 8000000},
                                        "hide_solvent": {"type": "boolean"}, "title": S, "output_dir": S},
                                       ["structure_file"])),
        types.Tool(name="open_gui", annotations=writes,
                   description="Start (once) the local browser GUI and return its URL. Optionally preload a "
                               "structure. The server binds 127.0.0.1; remote users need an SSH tunnel.",
                   inputSchema=_schema({"structure_file": FILE, "trajectory_file": TRAJ,
                                        "port": {"type": "integer", "minimum": 0, "maximum": 65535}})),
        types.Tool(name="show_structure", annotations=ro,
                   description="Show a structure (and trajectory) in the interactive viewer inline, with triage "
                               "findings, confidence colouring and playback. Needs an MCP Apps host; otherwise "
                               "use open_gui.",
                   inputSchema=_schema({"structure_file": FILE, "trajectory_file": TRAJ,
                                        "hide_solvent": {"type": "boolean"},
                                        "superpose": {"type": "boolean", "default": False},
                                        "max_frames": {"type": "integer", "minimum": 0, "default": 300}},
                                       ["structure_file"]),
                   _meta={"ui": {"resourceUri": UI_URI}, "ui/resourceUri": UI_URI}),
        types.Tool(name="viewer_rpc",
                   description="Internal channel used by the protein-spa viewer UI. Not for direct use.",
                   inputSchema=_schema({"op": S, "args": {"type": "object"}}, ["op"]),
                   _meta={"ui": {"resourceUri": UI_URI, "visibility": ["app"]}}),
    ]


def compact_triage(result: dict, max_findings: int = 60, include_atoms: bool = False) -> dict:
    if not result.get("success"):
        return result
    out = {k: v for k, v in result.items() if k not in ("findings", "confidence")}
    conf = result.get("confidence") or {}
    out["confidence"] = {k: v for k, v in conf.items() if k != "per_residue"}
    ordered = sorted(result["findings"], key=lambda f: SEVERITY_ORDER.get(f["severity"], 9))
    keep = ("id", "category", "severity", "title", "detail", "checklist", "provenance") + (("atoms",) if include_atoms else ())
    out["findings"] = [{k: f[k] for k in keep if k in f} for f in ordered[:max_findings]]
    if len(ordered) > max_findings:
        out["findings_omitted"] = len(ordered) - max_findings
    return out


class SpaMcp:
    def __init__(self, backend: Backend):
        self.backend = backend
        self.gui = None

    # ------------------------------------------------------------------ tools
    def call(self, name: str, a: dict):
        from mcp import types

        if name == "triage_structure":
            from protein_spa.viz.triage import triage_structure

            return compact_triage(triage_structure(a["structure_file"]), int(a.get("max_findings", 60)),
                                  bool(a.get("include_atoms", False)))
        if name == "render_structure_preview":
            from protein_spa.viz.preview import render_structure_preview

            opts = {k: a[k] for k in ("style", "views", "finding_id", "atoms", "width", "height") if k in a}
            opts.setdefault("width", 1000)
            opts.setdefault("height", 750)
            res = render_structure_preview(a["structure_file"], output_dir=a.get("output_dir")
                                           or str(self.backend.out("previews")), **opts)
            blocks = [types.TextContent(type="text", text=json.dumps(res, indent=1))]
            if res.get("success") and a.get("return_images", True):
                for png in res["pngs"]:
                    blocks.append(types.ImageContent(type="image", mimeType="image/png",
                                                     data=base64.b64encode(Path(png).read_bytes()).decode()))
            return blocks, res
        if name == "register_visual_review":
            from protein_spa.viz.review import register_visual_review

            a = dict(a)
            a.setdefault("output_dir", str(self.backend.out("reviews")))
            return register_visual_review(**a)
        if name == "list_visual_reviews":
            from protein_spa.viz.review import list_visual_reviews

            return list_visual_reviews(a.get("output_dir") or str(self.backend.out("reviews")), a.get("structure_file"))
        if name == "analyze_trajectory":
            from protein_spa.viz.analysis import analyze_trajectory

            a = dict(a)
            a.setdefault("output_dir", str(self.backend.out("analysis")))
            res = analyze_trajectory(**a)
            res.pop("series", None)
            return res
        if name == "export_viewer_page":
            from protein_spa.viz.export import export_viewer_page

            a = dict(a)
            a.setdefault("output_dir", str(self.backend.out("exports")))
            return export_viewer_page(**a)
        if name == "open_gui":
            return self.open_gui(a)
        if name == "show_structure":
            res = self.backend.handle("open", {"structure_file": a["structure_file"],
                                               "trajectory_file": a.get("trajectory_file"),
                                               "hide_solvent": a.get("hide_solvent"),
                                               "superpose": bool(a.get("superpose", False)),
                                               "max_frames": int(a.get("max_frames", 300))})
            if not res.get("success"):
                return res
            info, tri = res["info"], res["triage"]
            summary = {"success": True, "session": res["session"], "structure": info["structure_name"],
                       "trajectory": info["trajectory_name"], "atoms_shown": info["atom_count"],
                       "frames": info["frame_count"],
                       "findings": tri.get("severity_counts") if tri.get("success") else None,
                       "note": "Shown in the inline viewer. If nothing appears, this client does not render "
                               "MCP Apps: call open_gui instead."}
            return summary
        if name == "viewer_rpc":
            return self.backend.handle(a.get("op", ""), a.get("args") or {})
        raise ValueError(f"Unknown tool {name}")

    def open_gui(self, a: dict) -> dict:
        from protein_spa.viz.gui import GuiServer, tunnel_hint

        if a.get("structure_file"):
            self.backend.initial = {"structure_file": str(Path(a["structure_file"]).expanduser().resolve()),
                                    "trajectory_file": str(Path(a["trajectory_file"]).expanduser().resolve())
                                    if a.get("trajectory_file") else None}
        if self.gui is None:
            port = int(a.get("port", os.environ.get("SPA_VIZ_PORT", 8765)))
            try:
                self.gui = GuiServer(self.backend, port=port)
            except OSError:
                self.gui = GuiServer(self.backend, port=0)
            self.gui.start_background()
        port = self.gui.server_address[1]
        return {"success": True, "url": self.gui.url, "port": port, "tunnel": tunnel_hint(port),
                "preloaded": self.backend.initial,
                "note": "The URL contains an access token; share it only with people who may use this machine."}


def build_server(backend: Backend):
    from mcp import types
    from mcp.server.lowlevel import Server
    from mcp.server.lowlevel.helper_types import ReadResourceContents

    app = SpaMcp(backend)
    server = Server("protein-spa", version=__version__, instructions=INSTRUCTIONS)
    specs = tool_specs()

    @server.list_tools()
    async def _list_tools():
        return specs

    @server.call_tool()
    async def _call_tool(name: str, arguments: dict):
        try:
            result = await anyio.to_thread.run_sync(app.call, name, arguments or {})
        except Exception as exc:  # noqa: BLE001 - every failure goes back to the client as a tool error
            result = {"success": False, "error_code": "internal_error", "message": f"{type(exc).__name__}: {exc}"}
        if isinstance(result, tuple):
            blocks, payload = result
            return types.CallToolResult(content=blocks, structuredContent=payload,
                                        isError=payload.get("success") is False)
        text = json.dumps(result, indent=1) if name != "viewer_rpc" else (
            "ok" if result.get("success", True) else result.get("message", "error"))
        return types.CallToolResult(content=[types.TextContent(type="text", text=text)],
                                    structuredContent=result, isError=result.get("success") is False)

    @server.list_resources()
    async def _list_resources():
        return [types.Resource(uri=UI_URI, name="protein-spa viewer", mimeType=UI_MIME,
                               description="Interactive Mol* viewer with triage, previews, reviews and analysis",
                               _meta=UI_META)]

    @server.read_resource()
    async def _read_resource(uri):
        if str(uri) != UI_URI:
            raise ValueError(f"Unknown resource {uri}")
        return [ReadResourceContents(content=render_page("mcp-app"), mime_type=UI_MIME, meta=UI_META)]

    return server, app


def run_stdio(backend: Backend) -> None:
    """Serve over stdio. Native code (e.g. the DCD reader) may print to fd 1, so the
    protocol gets a private duplicate of stdout and fd 1 is pointed at stderr."""
    from mcp.server.stdio import stdio_server

    protocol_fd = os.dup(1)
    os.dup2(2, 1)
    sys.stdout = sys.stderr
    out = anyio.wrap_file(io.TextIOWrapper(os.fdopen(protocol_fd, "wb"), encoding="utf-8", newline="\n"))
    inp = anyio.wrap_file(io.TextIOWrapper(sys.stdin.buffer, encoding="utf-8"))
    server, _ = build_server(backend)

    async def main():
        async with stdio_server(stdin=inp, stdout=out) as (read, write):
            await server.run(read, write, server.create_initialization_options())

    anyio.run(main)
