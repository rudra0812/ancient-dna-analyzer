"""Standalone synthetic service for a deployment-contract review."""
import json
import os
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer


def health_payload():
    return {"status": "ok", "service": "sequence-analysis-demo"}


def configured_port():
    return int(os.environ.get("APP_PORT", "8080"))


class Handler(BaseHTTPRequestHandler):
    def do_GET(self):
        if self.path != "/health":
            self.send_error(404)
            return
        body = json.dumps(health_payload()).encode()
        self.send_response(200)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


if __name__ == "__main__":
    with ThreadingHTTPServer(("0.0.0.0", configured_port()), Handler) as server:
        server.serve_forever()
