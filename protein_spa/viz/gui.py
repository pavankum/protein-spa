"""Local browser GUI: a small HTTP server in front of the Backend.

Security model (it reads files and runs PyMOL on your behalf):
* binds to 127.0.0.1 only; reach it from a laptop with an SSH tunnel;
* every URL lives under a random capability token (``/<token>/``);
* the Host header must be the loopback address (DNS-rebinding guard) and
  API calls must be same-origin JSON POSTs;
* pages carry a strict Content-Security-Policy; generated files are served only
  from the output folder, and exported HTML is served sandboxed.
"""

from __future__ import annotations

import json
import os
import secrets
import sys
import threading
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, unquote, urlsplit

from protein_spa.viz.backend import Backend
from protein_spa.viz.pages import render_page

CDN = "https://cdn.jsdelivr.net"
# Mol* 5.x evaluates strings while it initialises, so script-src needs 'unsafe-eval'.
EVAL = "'unsafe-eval'"
MAX_BODY = 1_000_000


def page_csp(nonce: str) -> str:
    return "; ".join([
        "default-src 'none'", f"script-src 'nonce-{nonce}' {EVAL} {CDN}", f"style-src 'unsafe-inline' {CDN}",
        "img-src 'self' data: blob:", "connect-src 'self' data: blob:", f"font-src {CDN} data:",
        "worker-src blob:", "base-uri 'none'", "form-action 'none'", "frame-ancestors 'none'"])


EXPORT_CSP = "; ".join([
    "sandbox allow-scripts", "default-src 'none'", f"script-src 'unsafe-inline' {EVAL} {CDN}",
    f"style-src 'unsafe-inline' {CDN}", "img-src data: blob:", "connect-src data: blob:", f"font-src {CDN} data:",
    "worker-src blob:", "base-uri 'none'", "form-action 'none'"])


class _Handler(BaseHTTPRequestHandler):
    server_version = "spa_viz"
    sys_version = ""

    # ------------------------------------------------------------------ plumbing
    def log_message(self, fmt, *args):  # keep the token out of logs
        if self.server.verbose:
            sys.stderr.write("gui: %s %s\n" % (self.command, self.path.split("?")[0].replace(self.server.token, "<token>")))

    def _send(self, status, body: bytes, content_type: str, csp: str | None = None):
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Cross-Origin-Resource-Policy", "same-origin")
        if csp:
            self.send_header("Content-Security-Policy", csp)
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _json(self, payload: dict, status=HTTPStatus.OK):
        if payload.get("success") is False and status == HTTPStatus.OK:
            status = HTTPStatus.FORBIDDEN if payload.get("error_code") == "not_allowed" else HTTPStatus.BAD_REQUEST
        self._send(status, json.dumps(payload).encode(), "application/json")

    def _route(self):
        """Path after the token prefix, or None when the request must be refused."""
        host = (self.headers.get("Host") or "").lower()
        if host not in self.server.allowed_hosts:
            self._send(HTTPStatus.MISDIRECTED_REQUEST, b"Unknown host", "text/plain")
            return None
        parts = urlsplit(self.path)
        prefix = f"/{self.server.token}/"
        if not parts.path.startswith(prefix) and parts.path != prefix.rstrip("/"):
            self._send(HTTPStatus.NOT_FOUND, b"Not found", "text/plain")
            return None
        return parts.path[len(prefix):], parse_qs(parts.query)

    # ------------------------------------------------------------------ methods
    def do_GET(self):
        routed = self._route()
        if routed is None:
            return
        path, query = routed
        backend: Backend = self.server.backend
        if path in ("", "index.html"):
            if self.path.rstrip("?").endswith(self.server.token):          # make relative URLs resolve
                self.send_response(HTTPStatus.MOVED_PERMANENTLY)
                self.send_header("Location", f"/{self.server.token}/")
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
            nonce = secrets.token_urlsafe(16)
            body = render_page("http", nonce=nonce).encode()
            return self._send(HTTPStatus.OK, body, "text/html; charset=utf-8", page_csp(nonce))
        if path == "api/frame":
            try:
                data = backend.frame_bytes(query.get("sid", [""])[0], int(query.get("index", ["-1"])[0]))
            except (KeyError, ValueError) as exc:
                return self._json({"success": False, "message": str(exc)}, HTTPStatus.NOT_FOUND)
            return self._send(HTTPStatus.OK, data, "application/octet-stream")
        if path == "files":
            try:
                target, mime = backend.output_file(query.get("path", [""])[0])
            except PermissionError as exc:
                return self._send(HTTPStatus.FORBIDDEN, str(exc).encode(), "text/plain")
            csp = EXPORT_CSP if mime.startswith("text/html") else "default-src 'none'; sandbox"
            return self._send(HTTPStatus.OK, target.read_bytes(), mime, csp)
        if path == "favicon.ico":
            return self._send(HTTPStatus.NO_CONTENT, b"", "image/x-icon")
        self._send(HTTPStatus.NOT_FOUND, b"Not found", "text/plain")

    do_HEAD = do_GET

    def _upload(self):
        """Raw file body from the browser's file picker, so any local file can be viewed."""
        from protein_spa.viz.backend import MAX_UPLOAD

        length = int(self.headers.get("Content-Length") or 0)
        if length <= 0:
            return self._json({"success": False, "message": "Empty upload"}, HTTPStatus.BAD_REQUEST)
        if length > MAX_UPLOAD:
            return self._json({"success": False, "message": "File too large"}, HTTPStatus.REQUEST_ENTITY_TOO_LARGE)
        name = unquote(self.headers.get("X-Spa-Filename") or "")
        data = bytearray()
        while len(data) < length:
            chunk = self.rfile.read(min(1 << 20, length - len(data)))
            if not chunk:
                break
            data.extend(chunk)
        if len(data) != length:
            return self._json({"success": False, "message": "Upload ended early"}, HTTPStatus.BAD_REQUEST)
        try:
            return self._json(self.server.backend.save_upload(name, bytes(data)))
        except ValueError as exc:
            return self._json({"success": False, "message": str(exc)}, HTTPStatus.BAD_REQUEST)
        except OSError as exc:
            return self._json({"success": False, "message": f"Could not store the file: {exc}"},
                              HTTPStatus.INTERNAL_SERVER_ERROR)

    def do_POST(self):
        routed = self._route()
        if routed is None:
            return
        path, _ = routed
        origin = self.headers.get("Origin")
        if origin is not None and origin.lower() not in self.server.allowed_origins:
            return self._json({"success": False, "message": "Cross-origin request refused"}, HTTPStatus.FORBIDDEN)
        if path == "upload":
            return self._upload()
        if (self.headers.get("Content-Type") or "").split(";")[0].strip() != "application/json":
            return self._json({"success": False, "message": "Send application/json"}, HTTPStatus.UNSUPPORTED_MEDIA_TYPE)
        length = int(self.headers.get("Content-Length") or 0)
        if length > MAX_BODY:
            return self._json({"success": False, "message": "Request too large"}, HTTPStatus.REQUEST_ENTITY_TOO_LARGE)
        if not path.startswith("api/"):
            return self._json({"success": False, "message": "Not found"}, HTTPStatus.NOT_FOUND)
        try:
            args = json.loads(self.rfile.read(length) or b"{}")
            if not isinstance(args, dict):
                raise ValueError
        except ValueError:
            return self._json({"success": False, "message": "Body must be a JSON object"}, HTTPStatus.BAD_REQUEST)
        self._json(self.server.backend.handle(path[4:], args))


class GuiServer(ThreadingHTTPServer):
    daemon_threads = True

    def __init__(self, backend: Backend, port: int = 0, token: str | None = None, verbose: bool = False):
        super().__init__(("127.0.0.1", port), _Handler)
        self.backend, self.verbose = backend, verbose
        self.token = token or os.environ.get("SPA_VIZ_TOKEN") or secrets.token_urlsafe(18)
        if len(self.token) < 16 or not self.token.replace("-", "").replace("_", "").isalnum():
            raise ValueError("The access token must be >= 16 URL-safe characters")
        port = self.server_address[1]
        self.allowed_hosts = {f"127.0.0.1:{port}", f"localhost:{port}"}
        self.allowed_origins = {f"http://{h}" for h in self.allowed_hosts}
        self._thread = None

    @property
    def url(self) -> str:
        return f"http://127.0.0.1:{self.server_address[1]}/{self.token}/"

    def start_background(self) -> str:
        if self._thread is None:
            self._thread = threading.Thread(target=self.serve_forever, name="spa-viz-gui", daemon=True)
            self._thread.start()
        return self.url


def tunnel_hint(port: int) -> str:
    return (f"From your laptop: ssh -N -L {port}:127.0.0.1:{port} <this-host>, then open the URL "
            f"(the same port must be used on both ends).")
