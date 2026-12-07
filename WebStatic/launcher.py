"""
Ultra-lightweight standalone desktop launcher for Size Strain Model (SSM).
Uses ONLY the Python standard library to serve the bundled WebStatic/ SPA locally
and open the user's default web browser automatically.
"""

from __future__ import annotations

import functools
import http.server
import os
import socket
import socketserver
import sys
import threading
import webbrowser
from pathlib import Path


def get_static_root() -> Path:
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        return Path(sys._MEIPASS) / "web"  # type: ignore[attr-defined]
    return Path(__file__).resolve().parent


class QuietHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, format: str, *args) -> None:  # noqa: A002
        pass


class ThreadingHTTPServer(socketserver.ThreadingMixIn, http.server.HTTPServer):
    daemon_threads = True
    allow_reuse_address = True


def find_available_port(preferred: int) -> int:
    for port in (preferred, 0):
        try:
            with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
                s.bind(("127.0.0.1", port))
                return int(s.getsockname()[1])
        except OSError:
            continue
    return 0


def main() -> None:
    web_root = get_static_root()

    if "--check" in sys.argv:
        required = [
            web_root / "index.html",
            web_root / "app.js",
            web_root / "ssm_engine.js",
            web_root / "static" / "styles.css",
            web_root / "static" / "ssm.ico",
            web_root / "data" / "Instrumental_data.csv",
            web_root / "data" / "Experimental_data.csv",
            web_root / "data" / "CeO2_Tutorial_Files.zip",
            web_root / "data" / "CeO2_instrumental.csv",
            web_root / "data" / "CeO2_sample_9peaks.csv",
        ]
        missing = [str(p) for p in required if not p.exists()]
        if missing:
            raise RuntimeError(f"Missing bundled web files: {missing}")
        print("SSM lightweight executable self-check passed.")
        return

    preferred_port = int(os.environ.get("PORT", "5000"))
    port = find_available_port(preferred_port)
    handler = functools.partial(QuietHandler, directory=str(web_root))
    server = ThreadingHTTPServer(("127.0.0.1", port), handler)
    actual_port = server.server_address[1]
    url = f"http://127.0.0.1:{actual_port}/index.html#home"

    if "--no-browser" not in sys.argv:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()

    print(f"Size Strain Model (SSM) running locally at: {url}")
    print("Keep this window open while using SSM in your browser. Press Ctrl+C to exit.")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down SSM...")
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
