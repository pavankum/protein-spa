"""Headless Chromium (SwiftShader WebGL) checks of the GUI, the MCP App, and exported pages.

Needs Playwright with Chromium and network access to cdn.jsdelivr.net (Mol*).
Screenshots go to $SPA_VIZ_SHOTS when set.
"""

from __future__ import annotations

import json
import os
import time
from pathlib import Path

import pytest

from conftest import PIAS1, REPO, need

playwright = pytest.importorskip("playwright.sync_api")
CHROME_ARGS = ["--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--ignore-gpu-blocklist"]


@pytest.fixture(scope="module")
def browser():
    with playwright.sync_playwright() as p:
        try:
            b = p.chromium.launch(args=CHROME_ARGS)
        except Exception as exc:  # noqa: BLE001
            pytest.skip(f"Chromium not available: {exc}")
        yield b
        b.close()


def watch(page, problems: list):
    page.on("console", lambda m: problems.append(f"{m.type}: {m.text}") if m.type == "error" else None)
    page.on("pageerror", lambda e: problems.append(f"pageerror: {e}"))


def wait_until(target, expression: str, timeout: float = 120):
    """Poll with evaluate(): the pages' CSP forbids the eval that wait_for_function uses."""
    end = time.time() + timeout
    while time.time() < end:
        try:
            if target.evaluate(f"() => !!({expression})"):
                return
        except playwright.Error as exc:            # the frame may still be navigating
            if "context was destroyed" not in str(exc):
                raise
        time.sleep(0.25)
    raise AssertionError(f"timed out: {expression}; status={target.evaluate('() => document.querySelector(\"#status\")?.textContent')}")


READY = "window.spaState && window.spaState.info && !/^(Loading|Opening|Starting)/.test(document.querySelector('#status').textContent)"


def shot(page, name):
    if os.environ.get("SPA_VIZ_SHOTS"):
        Path(os.environ["SPA_VIZ_SHOTS"]).mkdir(parents=True, exist_ok=True)
        page.screenshot(path=str(Path(os.environ["SPA_VIZ_SHOTS"]) / f"{name}.png"))


def test_gui_end_to_end(browser, md_fixture, tmp_path):
    from protein_spa.viz.backend import Backend
    from protein_spa.viz.gui import GuiServer

    top, dcd = md_fixture
    backend = Backend(roots=[REPO, top.parent], output_root=tmp_path / "out",
                      initial={"structure_file": str(need(PIAS1)), "trajectory_file": None})
    server = GuiServer(backend, port=0)
    server.start_background()
    problems: list = []
    page = browser.new_page(viewport={"width": 1400, "height": 900})
    watch(page, problems)
    try:
        page.goto(server.url)
        wait_until(page, READY)
        assert page.evaluate("() => typeof molstar") == "object"
        assert page.locator("#triage-list li").count() == 3
        page.locator("#triage-list li").first.click()
        wait_until(page, "window.spaState.selected && window.spaState.selected.category === 'empty_metal_site'")
        page.select_option("#color-mode", "plddt")
        page.select_option("#color-mode", "bfactor")
        shot(page, "gui-pias1-finding")

        page.locator('#tabs button[data-tab="open"]').click()
        page.fill("#structure-path", str(top))
        page.fill("#trajectory-path", str(dcd))
        page.click("#open-button")
        wait_until(page, READY + " && window.spaState.info.frame_count === 20")
        page.click("#play")
        wait_until(page, "window.spaState.frame >= 3", timeout=60)
        page.click("#play")
        page.locator('#tabs button[data-tab="analysis"]').click()
        page.click("#analysis-button")
        wait_until(page, "document.querySelectorAll('#analysis-results .chart').length === 3")
        page.locator('#tabs button[data-tab="export"]').click()
        page.fill("#export-frames", "4")
        page.click("#export-button")
        wait_until(page, "document.querySelector('#export-result a')")
        href = page.get_attribute("#export-result a", "href")
        shot(page, "gui-md-analysis")

        exported = browser.new_page()
        watch(exported, problems)
        exported.goto(server.url + href)                       # served sandboxed, no API access
        wait_until(exported, READY)
        assert exported.evaluate("() => window.spaState.info.frame_count") == 4
        assert exported.locator("#tabs button[data-tab='open']").is_hidden()
        exported.click("#next")
        wait_until(exported, "window.spaState.frame === 1")
        exported.close()
    finally:
        page.close()
        server.shutdown()
        server.server_close()
    assert not problems, problems


HOST_PAGE = """<!doctype html><html><body style="margin:0">
<iframe id="app" name="app" sandbox="allow-scripts" style="width:1300px;height:760px;border:0"></iframe>
<script>
  const frame = document.getElementById('app');
  window.hostLog = [];
  const reply = (id, result) => frame.contentWindow.postMessage({jsonrpc: '2.0', id, result}, '*');
  window.addEventListener('message', async (event) => {
    const m = event.data;
    if (event.source !== frame.contentWindow || !m || m.jsonrpc !== '2.0') return;
    window.hostLog.push(m.method || 'response');
    if (m.method === 'ui/initialize') {
      reply(m.id, {protocolVersion: m.params.protocolVersion, hostInfo: {name: 'test-host', version: '0'},
                   hostCapabilities: {serverTools: {}}, hostContext: {theme: 'light'}});
    } else if (m.method === 'ui/notifications/initialized') {
      frame.contentWindow.postMessage({jsonrpc: '2.0', method: 'ui/notifications/tool-result',
                                       params: JSON.parse(await window.pyShowStructure())}, '*');
    } else if (m.method === 'tools/call') {
      reply(m.id, JSON.parse(await window.pyCallTool(m.params.name, JSON.stringify(m.params.arguments))));
    } else if (m.id !== undefined && m.method) {
      reply(m.id, {});
    }
  });
</script></body></html>"""


def test_mcp_app_in_a_simulated_host(browser, tmp_path):
    """The MCP App page, rendered in a sandboxed iframe, talks to the server only via host postMessage."""
    from protein_spa.viz.backend import Backend
    from protein_spa.viz.mcp_server import SpaMcp
    from protein_spa.viz.pages import render_page

    app = SpaMcp(Backend(roots=[REPO], output_root=tmp_path / "out"))
    calls = []

    def tool_result(payload):
        return json.dumps({"content": [{"type": "text", "text": "ok"}], "structuredContent": payload,
                           "isError": payload.get("success") is False})

    def show_structure():
        return tool_result(app.call("show_structure", {"structure_file": str(need(PIAS1))}))

    def call_tool(name, arguments):
        calls.append((name, json.loads(arguments).get("op")))
        return tool_result(app.call(name, json.loads(arguments)))

    problems: list = []
    page = browser.new_page(viewport={"width": 1320, "height": 780})
    watch(page, problems)
    page.expose_function("pyShowStructure", show_structure)
    page.expose_function("pyCallTool", call_tool)
    page.set_content(HOST_PAGE)
    page.evaluate("html => { document.getElementById('app').srcdoc = html; }", render_page("mcp-app"))
    frame = page.frame_locator("#app")
    inner = page.frame(name="app")
    wait_until(inner, READY)
    assert inner.evaluate("() => document.body.classList.contains('mode-mcp-app')")
    assert {op for name, op in calls if name == "viewer_rpc"} >= {"config", "session", "structure"}
    frame.locator("#triage-list li").first.click()
    wait_until(inner, "window.spaState.selected")
    frame.locator('#tabs button[data-tab="confidence"]').click()
    assert frame.locator("#confidence-chart rect.bar").count() == 651
    shot(page, "mcp-app-host")
    assert page.evaluate("() => window.hostLog.includes('ui/notifications/size-changed')")
    page.close()
    assert not problems, problems
