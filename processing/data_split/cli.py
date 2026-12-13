"""Command line entry point for the PPD-9 split job."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .core import DEFAULT_COVERAGE, DEFAULT_DROP_EVIDENCE, DEFAULT_MIN_IDENTITY
from .job import JobSettings, run

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DATA_ROOT = REPO_ROOT / "ingestion" / "data"
DEFAULT_DATABASE_URL = "postgresql://crawler:crawler@localhost:5434/proteins"


def _ratios(value: str) -> dict[str, float]:
    parts = [chunk.strip() for chunk in value.split(",") if chunk.strip()]
    if len(parts) != 3:
        raise argparse.ArgumentTypeError("use train,val,test, for example 0.8,0.1,0.1")
    train, val, test = (float(part) for part in parts)
    return {"train": train, "val": val, "test": test}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="data_split",
        description="Cluster proteins with MMseqs2 and write leakage-free train/val/test splits.",
    )
    parser.add_argument("--data-root", type=Path, default=DEFAULT_DATA_ROOT)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--proteins", type=Path, default=None)
    parser.add_argument("--labels", type=Path, default=None)
    parser.add_argument("--contacts", type=Path, default=None)
    parser.add_argument("--residues", type=Path, default=None)
    parser.add_argument("--ids-file", type=Path, default=None)
    parser.add_argument(
        "--dataset-version", default="v1.0", help="Version tag written to the splits table."
    )
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--ratios", type=_ratios, default=None)
    parser.add_argument(
        "--drop-evidence",
        default=",".join(DEFAULT_DROP_EVIDENCE),
        help="Comma separated evidence codes removed from the labels (default: IEA).",
    )
    parser.add_argument("--min-seq-id", type=float, default=DEFAULT_MIN_IDENTITY)
    parser.add_argument("--coverage", type=float, default=DEFAULT_COVERAGE)
    parser.add_argument("--cov-mode", type=int, default=0)
    parser.add_argument(
        "--clusters",
        type=Path,
        default=None,
        help="Reuse an existing MMseqs2 cluster TSV instead of running easy-cluster.",
    )
    parser.add_argument(
        "--mmseqs", dest="mmseqs_executable", default=None, help="Path to a local mmseqs binary."
    )
    parser.add_argument("--docker-image", default="ghcr.io/soedinglab/mmseqs2")
    parser.add_argument("--skip-leakage", action="store_true")
    parser.add_argument("--allow-leak", action="store_true")
    parser.add_argument(
        "--database-url", default=None, help=f"Default: {DEFAULT_DATABASE_URL}"
    )
    parser.add_argument("--no-database", action="store_true", help="Do not write the splits table.")
    parser.add_argument("--json", action="store_true", help="Print the summary as JSON.")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    settings = JobSettings(
        data_root=args.data_root,
        output=args.output,
        proteins_path=args.proteins,
        labels_path=args.labels,
        contacts_path=args.contacts,
        residues_path=args.residues,
        id_file=args.ids_file,
        dataset_version=args.dataset_version,
        seed=args.seed,
        ratios=args.ratios,
        drop_evidence=[code for code in args.drop_evidence.split(",") if code.strip()],
        min_identity=args.min_seq_id,
        coverage=args.coverage,
        coverage_mode=args.cov_mode,
        clusters_tsv=args.clusters,
        mmseqs_executable=args.mmseqs_executable,
        docker_image=args.docker_image,
        skip_leakage=args.skip_leakage,
        allow_leak=args.allow_leak,
        database_url=None if args.no_database else (args.database_url or DEFAULT_DATABASE_URL),
    )
    summary = run(settings)

    if args.json:
        print(json.dumps(summary, indent=2, ensure_ascii=False))
    else:
        print(f"proteins    : {summary['proteins']}")
        print(f"clusters    : {summary['clusters']}")
        for split in ("train", "val", "test"):
            print(f"{split:<12}: {summary['split_sizes'][split]}")
        print(f"labels      : {summary['labels_after']} (before {summary['labels_before']})")
        print(f"leakage     : {summary['leakage_total']} hit(s)")
        print(f"mmseqs      : {summary['mmseqs_version']}")
        print(f"postgres    : {'written' if summary['database_rows'] else 'skipped'}")
        for name, seconds in summary["timings"].items():
            print(f"{name:<20}: {seconds} s")
        print(f"duration    : {summary['duration_seconds']} s")
        for warning in summary["warnings"]:
            print(f"  warning: {warning}", file=sys.stderr)
        print(f"output      : {summary['output']}")

    if summary["leakage_total"] and not settings.allow_leak:
        print("Leakage above the threshold found; see leakage_report.txt.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
