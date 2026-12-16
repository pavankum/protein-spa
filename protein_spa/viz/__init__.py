"""protein-spa visualization toolkit (``spa_viz``).

One set of structure-review tools, reachable three ways:

* a browser GUI (``python -m protein_spa.viz gui``) built around an interactive Mol* viewer,
* an MCP server (``python -m protein_spa.viz mcp``) for coding agents, which also serves
  the same GUI as an MCP App for hosts that render MCP App widgets,
* plain Python functions and CLI subcommands.

Design credit: the host-side trajectory streaming, PyMOL preview styles,
self-contained viewer page and visual-review record follow ideas from MDClaw
(https://github.com/matsunagalab/mdclaw, MIT). The code here is written for
protein-spa: it is organised around structure triage, so every viewer can jump
to a flagged atom set. Mol* 5.13.0 is loaded from jsDelivr, pinned by SRI hash.
"""

__version__ = "0.1.0"

TOOL_NAMES = (
    "triage_structure",
    "render_structure_preview",
    "register_visual_review",
    "list_visual_reviews",
    "analyze_trajectory",
    "export_viewer_page",
    "open_gui",
    "show_structure",
)
