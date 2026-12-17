"""Launch the loopback-only MomentRT Studio server."""

from __future__ import annotations
import argparse
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import multiprocessing
from typing import Any
from pathlib import Path
from threading import Lock
import webbrowser
from plotly.utils import PlotlyJSONEncoder
from plotly.offline import get_plotlyjs
import MomentRT.studio
import MomentRT.studio.worker


class StudioHandler(BaseHTTPRequestHandler):
    """Serve bundled resources and serialize local simulations."""

    assets = {
        "/": ("text/html", "index.html"),
        "/logo-dark.svg": ("image/svg+xml", "logo-dark.svg"),
        "/logo-light.svg": ("image/svg+xml", "logo-light.svg"),
        "/radiance.svg": ("image/svg+xml", "radiance.svg"),
        "/studio.css": ("text/css", "studio.css"),
        "/studio.js": ("text/javascript", "studio.js"),
        "/analysis.js": ("text/javascript", "analysis.js"),
        "/viewport.js": ("text/javascript", "viewport.js"),
    }
    computation = Lock()

    def respond(self, *, payload: bytes, mime: str, status: int = 200) -> None:
        """Write a response with explicit content length.

        Parameters
        ----------
        payload : bytes
            Encoded response body.
        mime : str
            Media type.
        status : int
            HTTP status code.
        """
        self.send_response(status)
        self.send_header("Content-Type", mime + "; charset=utf-8")
        self.send_header("Content-Length", str(len(payload)))
        self.send_header("X-Frame-Options", "DENY")
        self.end_headers()
        self.wfile.write(payload)

    def do_GET(self) -> None:
        """Serve the editor and local Plotly runtime."""
        if self.path == "/plotly.js":
            self.respond(payload=get_plotlyjs().encode(), mime="text/javascript")
        elif self.path in self.assets:
            mime, filename = self.assets[self.path]
            self.respond(payload=Path(__file__).with_name(filename).read_bytes(), mime=mime)
        else:
            self.send_error(404)

    def stream_solution(self, *, project: dict[str, Any]) -> None:
        """End the isolated solve when the browser closes its response.

        Parameters
        ----------
        project : dict
            Validated request body model, checked numerically in the worker.
        """
        self.send_response(200)
        self.send_header("Content-Type", "application/x-ndjson")
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        context = multiprocessing.get_context("spawn")
        reader, writer = context.Pipe(duplex=False)
        with reader, writer:
            worker = context.Process(target=MomentRT.studio.worker.run_simulation, kwargs={"project": project, "channel": writer}, daemon=True)
            worker.start()
            writer.close()
            try:
                while True:
                    # Heartbeats detect a cancelled browser request even in a native solver call.
                    message = reader.recv_bytes() if reader.poll(0.25) else b""
                    self.wfile.write(message + b"\n")
            except (EOFError, ConnectionError):
                pass
            finally:
                if worker.is_alive():
                    worker.terminate()
                worker.join(timeout=2)
                if worker.is_alive():
                    worker.kill()
                    worker.join()
                worker.close()

    def do_POST(self) -> None:
        """Accept only same-origin JSON simulation requests."""
        host = f"127.0.0.1:{self.connection.getsockname()[1]}"
        if self.path != "/evaluate" or self.headers.get("Host") != host or self.headers.get("Origin") != "http://" + host or self.headers.get_content_type() != "application/json":
            self.send_error(403)
            return
        try:
            length = int(self.headers.get("Content-Length", "0"))
            if not 0 < length <= 32768:
                raise ValueError("Invalid project size.")
            request = json.loads(self.rfile.read(length))
            with self.computation:
                if request.get("stream") is True and request["action"] == "solve":
                    self.stream_solution(project=request["project"])
                    return
                result = MomentRT.studio.evaluate(
                    project=request["project"],
                    action=request["action"],
                    detector=request.get("detector", "D1"),
                    active_source=request.get("activeSource"),
                    reference=request.get("reference") is True,
                )
                payload = json.dumps(result, cls=PlotlyJSONEncoder).encode()
        except Exception as error:
            self.respond(payload=json.dumps({"error": str(error)}).encode(), mime="application/json", status=400)
            return
        self.respond(payload=payload, mime="application/json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--no-browser", action="store_true")
    arguments = parser.parse_args()
    with ThreadingHTTPServer(("127.0.0.1", arguments.port), StudioHandler) as server:
        url = f"http://127.0.0.1:{server.server_port}/"
        print(f"MomentRT Studio at {url}", flush=True)
        if not arguments.no_browser:
            webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
