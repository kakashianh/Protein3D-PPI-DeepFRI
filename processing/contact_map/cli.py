"""Command line entry point for the contact map job."""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

from .core import DEFAULT_THRESHOLD
from .job import JobSettings, read_error_reports, run

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DATA_ROOT = REPO_ROOT / "ingestion" / "data"
DEFAULT_DATABASE_URL = "postgresql://crawler:crawler@localhost:5434/proteins"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="contact_map",
        description="Turn the residue table into Cα contact edges.",
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=DEFAULT_DATA_ROOT,
        help="Root of the ingestion data folder.",
    )
    parser.add_argument(
        "--residues",
        type=Path,
        default=None,
        help="Residue Parquet table (default: <data-root>/processed/residues).",
    )
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--errors-dir", type=Path, default=None)
    parser.add_argument(
        "--matrices-dir",
        type=Path,
        default=None,
        help="Write dense .npy matrices here (default: <data-root>/processed/contact_maps).",
    )
    parser.add_argument(
        "--matrix-ids-file",
        type=Path,
        default=None,
        help="Text file with one UniProt ID per line; write a .npy only for these.",
    )
    parser.add_argument(
        "--save-all-matrices",
        action="store_true",
        help="Write a .npy matrix for every protein.",
    )
    parser.add_argument(
        "--ids-file",
        type=Path,
        default=None,
        help="Text file with one UniProt ID per line; process only these.",
    )
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--threshold", type=float, default=DEFAULT_THRESHOLD)
    parser.add_argument("--min-degree", type=float, default=1.0)
    parser.add_argument("--max-degree", type=float, default=50.0)
    parser.add_argument("--partitions", type=int, default=None)
    parser.add_argument("--master", default="local[*]")
    parser.add_argument("--driver-memory", default="2g")
    parser.add_argument("--shuffle-partitions", type=int, default=8)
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
    residues = args.residues or args.data_root / "processed" / "residues"
    output = args.output or args.data_root / "processed" / "contacts"
    errors_dir = args.errors_dir or output / "_errors"
    matrices_dir = args.matrices_dir
    matrix_ids: list[str] | None = None

    if args.matrix_ids_file:
        matrix_ids = _read_ids(args.matrix_ids_file)
    if args.save_all_matrices or matrix_ids is not None:
        matrices_dir = matrices_dir or args.data_root / "processed" / "contact_maps"

    ids = _read_ids(args.ids_file) if args.ids_file else None

    settings = JobSettings(
        residues_path=residues,
        output=output,
        errors_dir=errors_dir,
        threshold=args.threshold,
        matrices_dir=matrices_dir,
        matrix_ids=matrix_ids,
        ids=ids,
        limit=args.limit,
        partitions=args.partitions,
        master=args.master,
        driver_memory=args.driver_memory,
        shuffle_partitions=args.shuffle_partitions,
        min_degree=args.min_degree,
        max_degree=args.max_degree,
    )
    summary = run(settings)

    if args.json:
        print(json.dumps(summary, indent=2, ensure_ascii=False))
    else:
        print(f"proteins total : {summary['proteins_total']}")
        print(f"proteins ok    : {summary['proteins_ok']}")
        print(f"proteins failed: {summary['proteins_failed']}")
        print(f"residues       : {summary['residues_total']}")
        print(f"edges          : {summary['edges_total']}")
        print(f"mean degree    : {summary['mean_degree']}")
        print(f"flagged        : {len(summary['flagged_proteins'])}")
        print(f"duration       : {summary['duration_seconds']} s")
        for error in summary["errors"][:10]:
            print(f"  {error['uniprot_id']}: {error['reason']}", file=sys.stderr)

    return 0 if summary["proteins_failed"] == 0 or summary["proteins_ok"] > 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
