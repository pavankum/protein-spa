"""Small shared helpers: errors, names, JSON output, file signatures."""

from __future__ import annotations

import json
import os
import re
import sys
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ASSETS = Path(__file__).with_name("assets")

# Mol* is not vendored: it loads from jsDelivr pinned to this exact build.
MOLSTAR_VERSION = "5.13.0"
MOLSTAR_JS = f"https://cdn.jsdelivr.net/npm/molstar@{MOLSTAR_VERSION}/build/viewer/molstar.js"
MOLSTAR_CSS = f"https://cdn.jsdelivr.net/npm/molstar@{MOLSTAR_VERSION}/build/viewer/molstar.css"
MOLSTAR_JS_SRI = "sha384-AYj8yOj0eWt7L72Y+hfKBCur/Js/y66s/lrQ5FYTJBQfeAIox7gZE8MV+KS8/Koc"
MOLSTAR_CSS_SRI = "sha384-D+V6b5rE0GHUfqRo0agsDJDSHDL0nCHDP4pdeWPVF/BoNpV+CGVWfNxyxyd/lDxN"


def error(code: str, message: str, hints: list[str] | None = None, **extra: Any) -> dict:
    """The one error shape every tool returns instead of raising."""
    return {"success": False, "error_code": code, "message": message, "hints": hints or [], **extra}


def now_iso() -> str:
    return datetime.now(timezone.utc).isoformat()


def require(module: str, feature: str, extra: str):
    """Import an optional dependency, or say which extra installs it."""
    import importlib

    try:
        return importlib.import_module(module)
    except ImportError:
        raise ValueError(
            f"{feature} needs the {module!r} package, which the viewer does not install by default. "
            f"Add it with: pip install -e '.[{extra}]'") from None


def sanitize_name(value: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value).strip())
    return cleaned.strip("._") or "structure"


def write_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, default=str))
    os.replace(str(tmp), str(path))


def signature(path: Path) -> tuple:
    """Identity of a file's current contents, cheap enough to check per request."""
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns


def default_output_dir(kind: str) -> Path:
    """Outputs go under $SPA_VIZ_OUTPUT (default ./spa_viz_output/<kind>)."""
    root = Path(os.environ.get("SPA_VIZ_OUTPUT", Path.cwd() / "spa_viz_output")).expanduser()
    out = root / kind
    out.mkdir(parents=True, exist_ok=True)
    return out.resolve()


def _flush_c_stdio() -> None:
    try:
        import ctypes

        ctypes.CDLL(None).fflush(None)
    except (OSError, AttributeError):
        pass


@contextmanager
def stdout_to_stderr():
    """Point fd 1 at stderr for the duration (native readers print chatter to stdout)."""
    sys.stdout.flush()
    saved = os.dup(1)
    os.dup2(2, 1)
    try:
        yield
    finally:
        sys.stdout.flush()
        _flush_c_stdio()            # C code buffers its own stdout; empty it while fd 1 is still stderr
        os.dup2(saved, 1)
        os.close(saved)
