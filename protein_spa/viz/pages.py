"""Assemble the single viewer page for its three uses.

* ``http``    – the local GUI server (scripts carry a CSP nonce),
* ``mcp-app`` – the MCP App resource rendered by a host in a sandboxed iframe,
* ``static``  – an exported file with the structure, frames and triage embedded.

The same index.html / viewer-core.js / app.js serve all three; only the
transport differs.
"""

from __future__ import annotations

import html
import json

from protein_spa.viz._util import ASSETS, MOLSTAR_CSS, MOLSTAR_CSS_SRI, MOLSTAR_JS, MOLSTAR_JS_SRI

MODES = ("http", "mcp-app", "static")


def _asset(name: str) -> str:
    text = (ASSETS / "gui" / name).read_text(encoding="utf-8")
    if name.endswith(".js") and "</script" in text.lower():
        raise ValueError(f"{name} contains '</script' and cannot be inlined")
    return text


def _embed_json(value) -> str:
    """JSON that is safe inside a <script type=application/json> element."""
    return (json.dumps(value, separators=(",", ":"))
            .replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026"))


def render_page(mode: str, *, nonce: str | None = None, data: dict | None = None, title: str | None = None) -> str:
    if mode not in MODES:
        raise ValueError(f"mode must be one of {MODES}")
    n = f' nonce="{html.escape(nonce)}"' if nonce else ""
    page = _asset("index.html")
    replacements = {
        "{{MOLSTAR_CSS}}": f'<link rel="stylesheet" href="{MOLSTAR_CSS}" integrity="{MOLSTAR_CSS_SRI}" crossorigin="anonymous">',
        "{{APP_CSS}}": f"<style>{_asset('style.css')}</style>",
        "{{MOLSTAR_JS}}": f'<script src="{MOLSTAR_JS}" integrity="{MOLSTAR_JS_SRI}" crossorigin="anonymous"{n}></script>',
        "{{APP_JS}}": "".join([
            f"<script{n}>window.SPA_MODE={json.dumps(mode)};</script>",
            f'<script type="application/json" id="spa-data">{_embed_json(data)}</script>' if data is not None else "",
            f"<script{n}>{_asset('viewer-core.js')}</script>",
            f"<script{n}>{_asset('app.js')}</script>",
        ]),
    }
    for key, value in replacements.items():
        if key not in page:
            raise ValueError(f"index.html is missing {key}")
        page = page.replace(key, value)
    if title:
        page = page.replace("<title>protein-spa · structure review</title>", f"<title>{html.escape(title)}</title>", 1)
    return page
