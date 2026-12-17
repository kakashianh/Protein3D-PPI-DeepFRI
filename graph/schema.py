"""Apply the PPD-14 JanusGraph schema (graph/schema.groovy)."""

from __future__ import annotations

from pathlib import Path

from .client import open_client, server_url

SCHEMA_FILE = Path(__file__).resolve().parent / "schema.groovy"


def apply_schema(url: str | None = None) -> list[str]:
    """Run schema.groovy on the server. Safe to repeat. Returns summary lines."""
    script = SCHEMA_FILE.read_text(encoding="utf-8")
    with open_client(url) as client:
        result = client.submit(script).all().result()
    return [str(line) for line in result]



def main() -> int:
    import argparse

    parser = argparse.ArgumentParser(description="Create the PPD-14 JanusGraph schema.")
    parser.add_argument("--url", default=server_url(), help="Gremlin Server websocket URL")
    args = parser.parse_args()
    summary = apply_schema(args.url)
    for line in summary:
        print(line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
