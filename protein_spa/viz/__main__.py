"""Command line: spa-viz {gui,mcp,triage,preview,review,analyze,export} ...

Also reachable as ``python -m protein_spa.viz`` or ``./spa-viz`` from the repo root.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path


def _print(result: dict) -> int:
    print(json.dumps(result, indent=2, default=str))
    return 0 if result.get("success", True) else 1


def _roots(args) -> list[Path]:
    roots = [Path(r) for r in (args.root or [])]
    env = os.environ.get("SPA_VIZ_ROOTS")
    if env:
        roots += [Path(r) for r in env.split(os.pathsep) if r]
    return roots or [Path.cwd()]


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="spa-viz", description="protein-spa structure review tools")
    sub = parser.add_subparsers(dest="command", required=True)

    def server_opts(p):
        p.add_argument("--root", action="append", help="Folder the GUI may open files from (repeatable; default: cwd)")
        p.add_argument("--output", help="Output folder (default: $SPA_VIZ_OUTPUT or ./spa_viz_output)")

    p = sub.add_parser("gui", help="Run the browser GUI on 127.0.0.1")
    p.add_argument("structure", nargs="?")
    p.add_argument("--traj")
    p.add_argument("--port", type=int, default=None,
                   help="Port (default $SPA_VIZ_PORT or 8765, then any free port; 0 picks a free one)")
    p.add_argument("--verbose", action="store_true")
    p.add_argument("--no-browser", action="store_true", help="Do not open a browser window")
    server_opts(p)

    p = sub.add_parser("mcp", help="Run the MCP server on stdio")
    server_opts(p)

    p = sub.add_parser("triage", help="Triage a PDB file")
    p.add_argument("structure")
    p.add_argument("--max-findings", type=int, default=60)
    p.add_argument("--full", action="store_true", help="Print every finding with atom indices")

    p = sub.add_parser("preview", help="Render PyMOL preview PNGs")
    p.add_argument("structure")
    p.add_argument("--style", default="overview")
    p.add_argument("--views", nargs="+")
    p.add_argument("--finding")
    p.add_argument("--output")

    p = sub.add_parser("review", help="Record a visual review of a preview image")
    p.add_argument("image", nargs="?")
    p.add_argument("--verdict", required=True)
    p.add_argument("--reviewer", default="human")
    p.add_argument("--summary", default="")
    p.add_argument("--check", action="append", default=[], metavar="NAME=RESULT")
    p.add_argument("--finding", action="append", default=[])
    p.add_argument("--structure")
    p.add_argument("--output")

    p = sub.add_parser("analyze", help="RMSD / Rg / RMSF for a DCD")
    p.add_argument("structure")
    p.add_argument("trajectory")
    p.add_argument("--align", default="backbone")
    p.add_argument("--rmsf", default="name CA")
    p.add_argument("--timestep-ps", type=float)
    p.add_argument("--output")

    p = sub.add_parser("export", help="Write a self-contained HTML viewer page")
    p.add_argument("structure")
    p.add_argument("--traj")
    p.add_argument("--max-frames", type=int, default=200)
    p.add_argument("--max-mb", type=float, default=8.0)
    p.add_argument("--title")
    p.add_argument("--output")

    args = parser.parse_args(argv)
    if args.command in ("gui", "mcp"):
        return _serve(args)
    from protein_spa.viz._util import stdout_to_stderr

    with stdout_to_stderr():
        result = _run(args)
    return _print(result)


def _serve(args) -> int:

    if args.command == "gui":
        from protein_spa.viz.backend import Backend
        from protein_spa.viz.gui import GuiServer, tunnel_hint

        roots = _roots(args)
        initial = None
        if args.structure:
            initial = {"structure_file": str(Path(args.structure).resolve()),
                       "trajectory_file": str(Path(args.traj).resolve()) if args.traj else None}
            if not args.root:
                roots.append(Path(args.structure).resolve().parent)
        backend = Backend(roots=roots, output_root=args.output, initial=initial)
        port = args.port if args.port is not None else int(os.environ.get("SPA_VIZ_PORT", 8765))
        try:
            server = GuiServer(backend, port=port, verbose=args.verbose)
        except OSError as exc:
            if args.port is not None or port == 0:
                print(f"Port {port} is not free ({exc}). Use --port 0 or another port.", file=sys.stderr)
                return 1
            print(f"Port {port} is in use ({exc}); taking a free one instead.", file=sys.stderr)
            try:
                server = GuiServer(backend, port=0, verbose=args.verbose)
            except OSError as exc2:
                print(f"No port available ({exc2}).", file=sys.stderr)
                return 1
        print(f"protein-spa GUI: {server.url}", flush=True)
        if not args.no_browser and not os.environ.get("SPA_VIZ_NO_BROWSER"):
            import webbrowser

            try:
                webbrowser.open(server.url)
            except Exception:  # noqa: BLE001 - a missing browser is not an error
                pass
        print(tunnel_hint(server.server_address[1]), flush=True)
        print("Allowed folders: " + ", ".join(map(str, backend.roots)), flush=True)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
        return 0

    if args.command == "mcp":
        from protein_spa.viz.backend import Backend

        try:
            from protein_spa.viz.mcp_server import run_stdio
        except ImportError as exc:
            print(f"The MCP server needs the 'mcp' package ({exc}). Install it with: "
                  f"pip install -e '.[mcp]'", file=sys.stderr)
            return 1

        run_stdio(Backend(roots=_roots(args), output_root=args.output))
        return 0

    return 2


def _run(args) -> dict:
    if args.command == "triage":
        from protein_spa.viz.mcp_server import compact_triage
        from protein_spa.viz.triage import triage_structure

        result = triage_structure(args.structure)
        return result if args.full else compact_triage(result, args.max_findings)

    if args.command == "preview":
        from protein_spa.viz.preview import render_structure_preview

        return render_structure_preview(args.structure, style=args.style, views=args.views,
                                               finding_id=args.finding, output_dir=args.output)

    if args.command == "review":
        from protein_spa.viz.review import register_visual_review

        checks = dict(c.split("=", 1) for c in args.check)
        return register_visual_review(args.image, verdict=args.verdict, reviewer=args.reviewer,
                                             summary=args.summary, checks=checks, findings=args.finding,
                                             structure_file=args.structure, output_dir=args.output)

    if args.command == "analyze":
        from protein_spa.viz.analysis import analyze_trajectory

        result = analyze_trajectory(args.structure, args.trajectory, align_selection=args.align,
                                    rmsf_selection=args.rmsf, timestep_ps=args.timestep_ps, output_dir=args.output)
        result.pop("series", None)
        return result

    if args.command == "export":
        from protein_spa.viz.export import export_viewer_page

        return export_viewer_page(args.structure, args.traj, output_dir=args.output, title=args.title,
                                         max_frames=args.max_frames, max_bytes=int(args.max_mb * 1e6))
    raise ValueError(args.command)


if __name__ == "__main__":
    sys.exit(main())
