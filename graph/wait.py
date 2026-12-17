"""Wait for the JanusGraph Gremlin Server and check the connection."""

from __future__ import annotations

import argparse
import socket
import time
from urllib.parse import urlparse

from .client import open_traversal, server_url


def _port_open(url: str | None = None) -> bool:
    parsed = urlparse(url or server_url())
    host = parsed.hostname or "127.0.0.1"
    port = parsed.port or 8182
    try:
        with socket.create_connection((host, port), timeout=1):
            return True
    except OSError:
        return False


def is_ready(url: str | None = None) -> bool:
    """Return True when the port is open and a simple Gremlin query succeeds."""
    if not _port_open(url):
        return False
    try:
        with open_traversal(url) as g:
            g.V().limit(1).count().next()
        return True
    except Exception:
        return False


def wait_for_server(url: str | None = None, timeout: float = 120.0, interval: float = 2.0) -> float:
    """Block until the server answers. Return the number of seconds waited."""
    start = time.monotonic()
    while True:
        if is_ready(url):
            return time.monotonic() - start
        if time.monotonic() - start >= timeout:
            raise TimeoutError(f"Gremlin Server did not answer within {timeout:.0f} s at {url or server_url()}")
        time.sleep(interval)


def main() -> int:
    parser = argparse.ArgumentParser(description="Wait for JanusGraph Gremlin Server.")
    parser.add_argument("--url", default=server_url())
    parser.add_argument("--timeout", type=float, default=120.0)
    parser.add_argument("--interval", type=float, default=2.0)
    args = parser.parse_args()
    waited = wait_for_server(args.url, args.timeout, args.interval)
    print(f"Gremlin Server is ready after {waited:.1f} s: {args.url}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
