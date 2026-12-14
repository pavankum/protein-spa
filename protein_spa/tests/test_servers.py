"""Backend confinement, GUI HTTP security, and the MCP server over real stdio."""

from __future__ import annotations

import json
import os
import sys
import urllib.error
import urllib.request
from pathlib import Path

import anyio
import pytest

from conftest import PIAS1, REPO, need
from protein_spa.viz.backend import Backend
from protein_spa.viz.gui import GuiServer


# ---------------------------------------------------------------------- backend
def test_backend_session_ops(md_fixture, tmp_path):
    top, dcd = md_fixture
    b = Backend(roots=[top.parent, REPO], output_root=tmp_path / "out")
    r = b.handle("open", {"structure_file": str(top), "trajectory_file": str(dcd)})
    assert r["success"] and r["info"]["frame_count"] == 20
    sid = r["session"]
    assert len(b.frame_bytes(sid, 0)) == r["info"]["atom_count"] * 12
    assert b.handle("session", {"sid": sid})["info"] == r["info"]
    assert b.handle("frame", {"sid": sid, "index": 999})["success"] is False
    assert b.handle("residue", {"sid": sid, "atom": 0})["shown"]
    assert b.handle("structure", {"sid": sid})["pdb"].startswith("CRYST1")
    assert b.handle("analysis", {"sid": sid})["frames"] == 20
    exp = b.handle("export", {"sid": sid, "max_frames": 3})
    assert exp["success"] and exp["frames"] == 3
    assert b.handle("file", {"path": exp["output_file"]})["mime"] == "text/html"


def test_backend_confinement(tmp_path):
    b = Backend(roots=[REPO], output_root=tmp_path / "out")
    assert b.handle("open", {"structure_file": "/etc/hosts"})["error_code"] == "not_allowed"
    assert b.handle("browse", {"path": "/"})["error_code"] == "not_allowed"
    assert b.handle("file", {"path": str(need(PIAS1))})["error_code"] == "not_allowed"   # not an output file
    secret = tmp_path / "out" / "notes.txt"
    secret.write_text("x")
    assert b.handle("file", {"path": str(secret)})["error_code"] == "not_allowed"         # type not served
    assert b.handle("__init__", {})["error_code"] == "unknown_operation"
    assert b.handle("open", {"bogus": 1})["error_code"] == "bad_arguments"
    assert b.handle("fetch", {"pdb_id": "../../x"})["success"] is False
    assert b.handle("session", {"sid": "nope"})["success"] is False


# ---------------------------------------------------------------------- GUI HTTP
@pytest.fixture()
def gui(tmp_path):
    server = GuiServer(Backend(roots=[REPO], output_root=tmp_path / "out"), port=0)
    server.start_background()
    yield server
    server.shutdown()
    server.server_close()


def _request(url, data=None, headers=None):
    req = urllib.request.Request(url, data=data, headers=headers or {}, method="POST" if data is not None else "GET")
    try:
        with urllib.request.urlopen(req, timeout=60) as resp:
            return resp.status, dict(resp.headers), resp.read()
    except urllib.error.HTTPError as exc:
        return exc.code, dict(exc.headers), exc.read()


def test_gui_page_and_csp(gui):
    status, headers, body = _request(gui.url)
    assert status == 200
    csp = headers["Content-Security-Policy"]
    nonce = csp.split("'nonce-", 1)[1].split("'", 1)[0]
    assert f'nonce="{nonce}"' in body.decode() and "frame-ancestors 'none'" in csp
    assert "https://cdn.jsdelivr.net" in csp and "default-src 'none'" in csp
    assert b"window.SPA_MODE=\"http\"" in body


def test_gui_refuses_foreign_requests(gui):
    base = gui.url
    assert _request(base.replace(gui.token, "x" * 24))[0] == 404
    assert _request(f"http://127.0.0.1:{gui.server_address[1]}/")[0] == 404
    assert _request(base, headers={"Host": "evil.example"})[0] == 421
    js = {"Content-Type": "application/json"}
    assert _request(base + "api/config", b"{}", {**js, "Origin": "http://evil.example"})[0] == 403
    assert _request(base + "api/config", b"{}", {"Content-Type": "text/plain"})[0] == 415
    assert _request(base + "api/config", b"[1]", js)[0] == 400
    status, _, body = _request(base + "api/config", b"{}", {**js, "Origin": f"http://127.0.0.1:{gui.server_address[1]}"})
    assert status == 200 and json.loads(body)["success"]
    assert _request(base + "files?path=/etc/hosts")[0] == 403


def test_gui_open_and_frames(gui):
    js = {"Content-Type": "application/json"}
    status, _, body = _request(gui.url + "api/open", json.dumps({"structure_file": str(need(PIAS1))}).encode(), js)
    assert status == 200
    sid = json.loads(body)["session"]
    status, headers, data = _request(gui.url + f"api/frame?sid={sid}&index=0")
    assert status == 200 and len(data) == 5036 * 12 and headers["Content-Type"] == "application/octet-stream"


# ---------------------------------------------------------------------- MCP over stdio
def test_mcp_stdio_protocol(md_fixture, tmp_path):
    from mcp import ClientSession, StdioServerParameters, types
    from mcp.client.stdio import stdio_client

    top, dcd = md_fixture
    env = {**os.environ, "SPA_VIZ_OUTPUT": str(tmp_path / "out"), "PYTHONPATH": str(REPO)}
    params = StdioServerParameters(command=sys.executable, args=["-m", "protein_spa.viz", "mcp", "--root", str(REPO),
                                                                 "--root", str(top.parent)], env=env, cwd=str(REPO))

    async def scenario():
        async with stdio_client(params) as (read, write):
            async with ClientSession(read, write) as session:
                init = await session.initialize()
                assert init.serverInfo.name == "protein-spa" and "triage_structure" in (init.instructions or "")
                tools = {t.name: t for t in (await session.list_tools()).tools}
                assert set(tools) >= {"triage_structure", "render_structure_preview", "register_visual_review",
                                      "list_visual_reviews", "analyze_trajectory", "export_viewer_page",
                                      "open_gui", "show_structure", "viewer_rpc"}
                assert tools["show_structure"].meta["ui"]["resourceUri"] == "ui://protein-spa/viewer.html"
                assert tools["viewer_rpc"].meta["ui"]["visibility"] == ["app"]

                resources = (await session.list_resources()).resources
                assert resources[0].mimeType == "text/html;profile=mcp-app"
                page = (await session.read_resource("ui://protein-spa/viewer.html")).contents[0]
                assert 'window.SPA_MODE="mcp-app"' in page.text
                assert page.meta["ui"]["csp"]["resourceDomains"] == ["https://cdn.jsdelivr.net"]

                tri = await session.call_tool("triage_structure", {"structure_file": str(need(PIAS1))})
                body = tri.structuredContent
                assert not tri.isError and body["findings"][0]["severity"] == "action"
                assert "atoms" not in body["findings"][0] and "per_residue" not in body["confidence"]

                if tools.get("render_structure_preview"):
                    from protein_spa.viz.preview import _pymol_executable

                    if _pymol_executable():
                        prev = await session.call_tool("render_structure_preview", {
                            "structure_file": str(PIAS1), "finding_id": "empty_metal_site-1",
                            "width": 320, "height": 240})
                        assert not prev.isError
                        assert any(isinstance(c, types.ImageContent) for c in prev.content)

                # A DCD session: the DCD reader prints to fd 1, which must not corrupt the protocol.
                shown = await session.call_tool("show_structure", {"structure_file": str(top), "trajectory_file": str(dcd)})
                assert not shown.isError and shown.structuredContent["frames"] == 20
                sid = shown.structuredContent["session"]
                rpc = await session.call_tool("viewer_rpc", {"op": "frame", "args": {"sid": sid, "index": 5}})
                import base64

                assert len(base64.b64decode(rpc.structuredContent["data"])) == shown.structuredContent["atoms_shown"] * 12
                bad = await session.call_tool("viewer_rpc", {"op": "open", "args": {"structure_file": "/etc/hosts"}})
                assert bad.isError and bad.structuredContent["error_code"] == "not_allowed"

                ana = await session.call_tool("analyze_trajectory", {"structure_file": str(top), "trajectory_file": str(dcd)})
                assert not ana.isError and "series" not in ana.structuredContent

    anyio.run(scenario)


def test_open_gui_tool(tmp_path):
    from protein_spa.viz.mcp_server import SpaMcp

    app = SpaMcp(Backend(roots=[REPO], output_root=tmp_path / "out"))
    first = app.call("open_gui", {"structure_file": str(need(PIAS1)), "port": 0})
    try:
        assert first["success"] and first["url"].startswith("http://127.0.0.1:")
        assert first["preloaded"]["structure_file"] == str(PIAS1)
        assert app.call("open_gui", {})["url"] == first["url"]          # one server per process
        status, _, body = _request(first["url"] + "api/config", b"{}", {"Content-Type": "application/json"})
        assert status == 200 and json.loads(body)["initial"]["structure_file"] == str(PIAS1)
    finally:
        app.gui.shutdown()
        app.gui.server_close()
