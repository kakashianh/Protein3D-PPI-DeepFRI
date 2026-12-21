"""Command line entry point for the PPD-22 therapeutics modules."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .common import DEFAULT_CONFIG, load_settings
from .dti import run_dti
from .screening import run_screening
from .toxicity import run_toxicity


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="therapeutics",
        description="PPD-22: toxicity prediction, drug-target interaction and drug screening.",
    )
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    commands = parser.add_subparsers(dest="command", required=True)
    tox_parser = commands.add_parser("toxicity", help="Train and evaluate the toxicity model.")
    tox_parser.add_argument("--force", action="store_true", help="Re-download labels and embeddings.")
    dti_parser = commands.add_parser("dti", help="Train and evaluate the DTI model on Davis.")
    dti_parser.add_argument("--force", action="store_true", help="Re-download data and embeddings.")
    scr_parser = commands.add_parser("screening", help="Dock the configured drugs on the target.")
    scr_parser.add_argument("--force", action="store_true", help="Re-prepare files and re-dock.")
    scr_parser.add_argument("--limit", type=int, default=None, help="Only use the first N drugs.")
    scr_parser.add_argument("--target", default=None, help="Override the UniProt target ID.")
    all_parser = commands.add_parser("all", help="Run toxicity, dti and screening.")
    all_parser.add_argument("--force", action="store_true", help="Recompute every step.")
    all_parser.add_argument("--skip-screening", action="store_true", help="Skip docking.")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    settings = load_settings(args.config)
    summary: dict = {}
    if args.command in ("toxicity", "all"):
        summary["toxicity"] = run_toxicity(settings, force=bool(getattr(args, "force", False)))
    if args.command in ("dti", "all"):
        summary["dti"] = run_dti(settings, force=bool(getattr(args, "force", False)))
    if args.command == "screening" or (args.command == "all" and not args.skip_screening):
        summary["screening"] = run_screening(
            settings,
            force=bool(getattr(args, "force", False)),
            limit=getattr(args, "limit", None),
            target=getattr(args, "target", None),
        )
    print(json.dumps(summary, indent=2, sort_keys=True, ensure_ascii=False, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
