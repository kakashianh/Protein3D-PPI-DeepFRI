"""Command line entry point for the mmCIF parse job."""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

from .job import JobSettings, read_error_reports, run

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DATA_ROOT = REPO_ROOT / "ingestion" / "data"
DEFAULT_DATABASE_URL = "postgresql://crawler:crawler@localhost:5434/proteins"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="parse_cif",
        description="Parse downloaded mmCIF files into a residue-level Parquet table.",
    )
    parser.add_argument("--data-root", type=Path, default=DEFAULT_DATA_ROOT)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--errors-dir", type=Path, default=None)
    parser.add_argument("--proteins", type=Path, default=None)
    parser.add_argument(
        "--database-url",
        default=os.getenv("DATABASE_URL", DEFAULT_DATABASE_URL),
    )
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--ids-file", type=Path, default=None)
    parser.add_argument("--partitions", type=int, default=None)
    parser.add_argument("--master", default="local[*]")
    parser.add_argument("--driver-memory", default="4g")
    parser.add_argument("--shuffle-partitions", type=int, default=8)
    parser.add_argument(
        "--retry-errors",
        action="store_true",
        help="Parse only the UniProt IDs listed in the error reports.",
    )
    parser.add_argument("--json", action="store_true", help="Print the summary as JSON.")
    return parser


def _read_ids(path: Path) -> list[str]:
    ids: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        value = line.strip()
        if value and not value.startswith("#"):
            ids.append(value.split()[0])
    return ids


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    output = args.output or args.data_root / "processed" / "residues"
    errors_dir = args.errors_dir or output / "_errors"
    proteins = args.proteins or args.data_root / "interim" / "proteins"

    ids = _read_ids(args.ids_file) if args.ids_file else None
    if args.retry_errors:
        retry_ids = [error["uniprot_id"] for error in read_error_reports(errors_dir)]
        ids = retry_ids if ids is None else sorted(set(ids) | set(retry_ids))
    if args.retry_errors and not ids:
        print(f"No error reports in {errors_dir}.", file=sys.stderr)
        return 0

    settings = JobSettings(
        data_root=args.data_root,
        output=output,
        errors_dir=errors_dir,
        database_url=args.database_url,
        proteins_path=proteins,
        limit=args.limit,
        ids=ids,
        partitions=args.partitions,
        master=args.master,
        driver_memory=args.driver_memory,
        shuffle_partitions=args.shuffle_partitions,
    )
    summary = run(settings)

    if args.json:
        print(json.dumps(summary, indent=2, ensure_ascii=False))
    else:
        print(f"files total : {summary['files_total']}")
        print(f"files ok    : {summary['files_ok']}")
        print(f"files failed: {summary['files_failed']}")
        print(f"residues    : {summary['residues_total']}")
        print(f"proteins    : {summary['proteins_total']}")
        print(f"mismatch    : {summary['proteins_with_mismatch']}")
        print(f"duration    : {summary['duration_seconds']} s")
        for error in summary["errors"][:10]:
            print(f"  {error['uniprot_id']}: {error['reason']}", file=sys.stderr)

    return 0 if summary["files_failed"] == 0 or summary["files_ok"] > 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
