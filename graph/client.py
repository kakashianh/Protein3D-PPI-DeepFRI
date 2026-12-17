"""Connection helpers for the JanusGraph Gremlin Server (PPD-14)."""

from __future__ import annotations

import os
from contextlib import contextmanager
from typing import Iterator

DEFAULT_URL = os.environ.get("JANUSGRAPH_URL", "ws://127.0.0.1:8182/gremlin")


def server_url() -> str:
    return os.environ.get("JANUSGRAPH_URL", DEFAULT_URL)


@contextmanager
def open_traversal(url: str | None = None) -> Iterator:
    """Yield a remote traversal source `g` and close the connection after use."""
    from gremlin_python.driver.driver_remote_connection import DriverRemoteConnection
    from gremlin_python.process.anonymous_traversal import traversal

    connection = DriverRemoteConnection(url or server_url(), "g")
    try:
        yield traversal().withRemote(connection)
    finally:
        connection.close()


@contextmanager
def open_client(url: str | None = None) -> Iterator:
    """Yield a Gremlin `Client` for script submissions (schema, bulk load)."""
    from gremlin_python.driver.client import Client

    client = Client(url or server_url(), "g")
    try:
        yield client
    finally:
        client.close()
