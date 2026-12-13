"""PPD-9 job: MMseqs2 clusters, GO label filter, splits table and leakage check."""

from __future__ import annotations

import json
import shutil
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from .core import (
    DEFAULT_COVERAGE,
    DEFAULT_COVERAGE_MODE,
    DEFAULT_DROP_EVIDENCE,
    DEFAULT_MIN_IDENTITY,
    DEFAULT_RATIOS,
    SPLIT_NAMES,
    assign_splits,
    build_split_frame,
    filter_labels,
    label_distribution,
    leakage_hits,
    move_unlabeled_clusters,
    parse_clusters,
    read_m8,
    sha256_file,
    sha256_text,
    split_sizes,
    write_fasta,
)

APP_NAME = "protein3d-ppd9-data-split"
DEFAULT_DOCKER_IMAGE = "ghcr.io/soedinglab/mmseqs2"
CONTAINER_ROOT = "/data"


@dataclass
class MMseqsRunner:
    """Run MMseqs2 from a local binary or from the Docker image."""

    root: Path
    executable: str | None = None
    docker_image: str | None = DEFAULT_DOCKER_IMAGE
    log: list[str] = field(default_factory=list)

    def _translate(self, value: str) -> str:
        path = Path(value)
        try:
            relative = path.resolve().relative_to(self.root.resolve())
        except ValueError:
            return value
        return f"{CONTAINER_ROOT}/{relative.as_posix()}"

    def command(self, args: Sequence[str]) -> list[str]:
        if self.executable:
            return [self.executable, *args]
        inner = [self._translate(arg) for arg in args]
        return [
            "docker",
            "run",
            "--rm",
            "-v",
            f"{self.root.resolve()}:{CONTAINER_ROOT}",
            # The image already sets ``mmseqs`` as its entry point.
            self.docker_image or DEFAULT_DOCKER_IMAGE,
            *inner,
        ]

    def run(self, args: Sequence[str]) -> str:
        command = self.command(args)
        self.log.append(" ".join(command))
        result = subprocess.run(
            command, capture_output=True, text=True, encoding="utf-8", errors="replace"
        )
        self.log.append(result.stdout.strip()[-2000:])
        if result.returncode != 0:
            raise RuntimeError(
                f"mmseqs failed ({result.returncode}): {' '.join(command)}\n"
                f"{result.stderr.strip()[-2000:]}"
            )
        return result.stdout

    def version(self) -> str:
        try:
            args = ["--help"] if self.executable else ["version"]
            if self.executable:
                result = subprocess.run(
                    [self.executable, "version"],
                    capture_output=True,
                    text=True,
                    encoding="utf-8",
                    errors="replace",
                )
                text = (result.stdout + result.stderr).strip().splitlines()
            else:
                command = self.command(["version"])
                self.log.append(" ".join(command))
                result = subprocess.run(
                    command, capture_output=True, text=True, encoding="utf-8", errors="replace"
                )
                text = (result.stdout + result.stderr).strip().splitlines()
        except OSError:
            return "unknown"
        return text[0].strip() if text else "unknown"


@dataclass
class JobSettings:
    data_root: Path
    output: Path | None = None
    labels_path: Path | None = None
    proteins_path: Path | None = None
    contacts_path: Path | None = None
    residues_path: Path | None = None
    ids: list[str] | None = None
    id_file: Path | None = None
    database_url: str | None = "postgresql://crawler:crawler@localhost:5434/proteins"
    dataset_version: str = "v1.0"
    seed: int = 0
    ratios: dict[str, float] | None = None
    drop_evidence: Sequence[str] = DEFAULT_DROP_EVIDENCE
    min_identity: float = DEFAULT_MIN_IDENTITY
    coverage: float = DEFAULT_COVERAGE
    coverage_mode: int = DEFAULT_COVERAGE_MODE
    clusters_tsv: Path | None = None
    mmseqs_executable: str | None = None
    docker_image: str | None = DEFAULT_DOCKER_IMAGE
    skip_leakage: bool = False
    allow_leak: bool = False

    def __post_init__(self) -> None:
        self.data_root = Path(self.data_root)
        processed = self.data_root / "processed"
        self.output = Path(self.output) if self.output else processed / "splits"
        self.labels_path = (
            Path(self.labels_path)
            if self.labels_path
            else self.data_root / "interim" / "go_annotations"
        )
        self.proteins_path = (
            Path(self.proteins_path)
            if self.proteins_path
            else self.data_root / "interim" / "proteins"
        )
        self.contacts_path = (
            Path(self.contacts_path) if self.contacts_path else processed / "contacts"
        )
        self.residues_path = (
            Path(self.residues_path) if self.residues_path else processed / "residues"
        )
        self.ratios = dict(self.ratios or DEFAULT_RATIOS)
        self.clusters_tsv = Path(self.clusters_tsv) if self.clusters_tsv else None
        self.id_file = Path(self.id_file) if self.id_file else None


def read_ids_file(path: Path) -> list[str]:
    """Read one UniProt ID per line; skip comments and an ``uniprot_id`` header."""

    ids: list[str] = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        value = line.strip()
        if not value or value.startswith("#"):
            continue
        first = value.split()[0]
        if first.lower() in {"uniprot_id", "uniprotid", "id"}:
            continue
        ids.append(first)
    return ids


def _dataset_ids(path: Path) -> set[str]:
    """Return the UniProt IDs stored in a Parquet dataset."""

    import pyarrow.dataset as ds

    if not path.exists():
        return set()
    dataset = ds.dataset(str(path), format="parquet", exclude_invalid_files=True)
    table = dataset.to_table(columns=["uniprot_id"])
    return set(table.column("uniprot_id").to_pylist())


def load_ids(settings: JobSettings) -> list[str]:
    """Pick the proteins to split: explicit IDs, or those with a contact map."""

    if settings.ids:
        return sorted(set(settings.ids))
    if settings.id_file:
        return sorted(set(read_ids_file(settings.id_file)))
    ids = _dataset_ids(settings.contacts_path)
    if not ids:
        ids = _dataset_ids(settings.residues_path)
    return sorted(ids)


def load_proteins(path: Path, ids: Sequence[str]):
    import pandas as pd
    import pyarrow.dataset as ds

    table = ds.dataset(str(path), format="parquet").to_table(
        columns=["uniprot_id", "sequence", "length"]
    )
    frame = table.to_pandas()
    frame = frame[frame["uniprot_id"].isin(set(ids))]
    return frame.drop_duplicates("uniprot_id").sort_values("uniprot_id")


def load_labels(path: Path, ids: Sequence[str]):
    import pyarrow.dataset as ds

    table = ds.dataset(str(path), format="parquet").to_table(
        columns=["uniprot_id", "go_id", "namespace", "evidence_code", "qualifier", "is_negative"]
    )
    frame = table.to_pandas()
    frame = frame[frame["uniprot_id"].isin(set(ids))]
    return frame[~frame["is_negative"].fillna(False)].reset_index(drop=True)


def _write_label_config(path: Path, settings: JobSettings) -> None:
    import yaml

    config = {
        "drop_evidence": list(settings.drop_evidence),
        "keep_flag": "IPI",
        "drop_is_negative": True,
        "namespace": "MF, BP, CC",
        "min_identity": settings.min_identity,
        "coverage": settings.coverage,
        "coverage_mode": settings.coverage_mode,
        "ratios": settings.ratios,
        "seed": settings.seed,
        "dataset_version": settings.dataset_version,
    }
    path.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")


def write_splits_postgres(frame, database_url: str | None, dataset_version: str) -> bool:
    """Replace the rows of one dataset version in the ``splits`` table."""

    if not database_url:
        return False
    import psycopg

    rows = [
        (
            row.uniprot_id,
            row.cluster_id,
            row.split,
            row.dataset_version,
            int(row.seed),
        )
        for row in frame.itertuples(index=False)
    ]
    with psycopg.connect(database_url) as conn:
        with conn.cursor() as cur:
            cur.execute(
                """
                CREATE TABLE IF NOT EXISTS splits (
                    uniprot_id text PRIMARY KEY,
                    cluster_id text NOT NULL,
                    split text NOT NULL,
                    dataset_version text NOT NULL,
                    seed integer NOT NULL
                )
                """
            )
            cur.execute("DELETE FROM splits WHERE dataset_version = %s", (dataset_version,))
            cur.executemany(
                "INSERT INTO splits (uniprot_id, cluster_id, split, dataset_version, seed)"
                " VALUES (%s, %s, %s, %s, %s)",
                rows,
            )
        conn.commit()
    return True


def _fasta_for_split(split_frame, proteins, split: str, path: Path) -> int:
    ids = split_frame.loc[split_frame["split"] == split, "uniprot_id"].tolist()
    sequences = proteins.set_index("uniprot_id")["sequence"]
    return write_fasta(((uid, sequences.get(uid, "")) for uid in ids), path)


def run_leakage_check(settings: JobSettings, split_frame, proteins, runner: MMseqsRunner) -> dict:
    """Search every pair of splits and report cross-split hits."""

    work = settings.output / "leakage"
    work.mkdir(parents=True, exist_ok=True)
    lengths = dict(zip(proteins["uniprot_id"], proteins["length"].astype(int)))
    fasta_paths = {}
    for split in SPLIT_NAMES:
        fasta_paths[split] = work / f"{split}.fasta"
        _fasta_for_split(split_frame, proteins, split, fasta_paths[split])

    pairs = [("val", "train"), ("test", "train"), ("test", "val")]
    report: dict = {"threshold_identity": settings.min_identity, "pairs": {}, "hits": []}
    for query, target in pairs:
        if not fasta_paths[query].exists() or not fasta_paths[target].exists():
            continue
        out = work / f"{query}_vs_{target}.m8"
        runner.run(
            [
                "easy-search",
                str(fasta_paths[query]),
                str(fasta_paths[target]),
                str(out),
                str(work / f"tmp_{query}_{target}"),
                "-e",
                "10",
                "--max-seqs",
                "1000",
                "--format-output",
                "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits",
            ]
        )
        rows = read_m8(out)
        hits = leakage_hits(rows, lengths, settings.min_identity, settings.coverage)
        report["pairs"][f"{query}_vs_{target}"] = {
            "alignments": len(rows),
            "leaks": len(hits),
        }
        report["hits"].extend({**hit, "pair": f"{query}_vs_{target}"} for hit in hits)
    report["total_leaks"] = len(report["hits"])
    return report


def _write_leakage_report(path: Path, report: dict) -> None:
    lines = [
        "PPD-9 leakage check",
        f"identity >= {report['threshold_identity']:.2f}, coverage >= {report.get('coverage', 0):.2f}",
        "",
    ]
    for pair, counts in report["pairs"].items():
        lines.append(f"{pair}: {counts['alignments']} alignments, {counts['leaks']} over threshold")
    lines.append("")
    if report["hits"]:
        lines.append("Cross-split hits over the threshold:")
        for hit in report["hits"][:50]:
            lines.append(
                f"  {hit['pair']}: {hit['query']} -> {hit['target']} "
                f"identity={hit['identity']:.3f} coverage={hit['coverage']:.3f}"
            )
        if len(report["hits"]) > 50:
            lines.append(f"  ... {len(report['hits']) - 50} more")
    else:
        lines.append("No cross-split pair passes the threshold.")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run(settings: JobSettings) -> dict:
    """Run the split job and return a summary dict."""

    import pandas as pd
    import pyarrow as pa
    import pyarrow.parquet as pq

    started = time.perf_counter()
    timings: dict[str, float] = {}
    output = settings.output
    output.mkdir(parents=True, exist_ok=True)

    step = time.perf_counter()
    ids = load_ids(settings)
    proteins = load_proteins(settings.proteins_path, ids)
    missing = sorted(set(ids) - set(proteins["uniprot_id"]))
    ids = sorted(set(proteins["uniprot_id"]))
    fasta_path = output / "proteins.fasta"
    fasta_count = write_fasta(
        zip(proteins["uniprot_id"], proteins["sequence"]), fasta_path
    )
    timings["fasta_seconds"] = round(time.perf_counter() - step, 2)

    if fasta_count == 0:
        raise SystemExit(f"No sequence to cluster in {settings.proteins_path}")

    step = time.perf_counter()
    runner = MMseqsRunner(
        root=settings.data_root,
        executable=settings.mmseqs_executable,
        docker_image=settings.docker_image,
    )
    cluster_command = "reused"
    if settings.clusters_tsv:
        clusters_tsv = settings.clusters_tsv
        mmseqs_version = "reused"
    else:
        mmseqs_version = runner.version()
        cluster_prefix = output / "mmseqs" / "clusters"
        cluster_prefix.parent.mkdir(parents=True, exist_ok=True)
        cluster_args = [
            "easy-cluster",
            str(fasta_path),
            str(cluster_prefix),
            str(output / "mmseqs" / "tmp"),
            "--min-seq-id",
            str(settings.min_identity),
            "-c",
            str(settings.coverage),
            "--cov-mode",
            str(settings.coverage_mode),
        ]
        cluster_command = " ".join(runner.command(cluster_args))
        runner.run(cluster_args)
        clusters_tsv = cluster_prefix.with_name(cluster_prefix.name + "_cluster.tsv")
    timings["cluster_seconds"] = round(time.perf_counter() - step, 2)
    clusters = parse_clusters(clusters_tsv)
    unclustered = sorted(set(ids) - set(clusters))
    if unclustered:
        raise ValueError(f"{len(unclustered)} protein(s) have no cluster: {unclustered[:5]}")

    step = time.perf_counter()
    labels = load_labels(settings.labels_path, ids)
    filtered = filter_labels(labels, settings.drop_evidence)
    filtered_path = output / "go_annotations_filtered.parquet"
    pq.write_table(pa.Table.from_pandas(filtered, preserve_index=False), filtered_path)
    _write_label_config(output / "label_filter.yaml", settings)
    timings["labels_seconds"] = round(time.perf_counter() - step, 2)

    step = time.perf_counter()
    assignments = assign_splits(clusters, settings.ratios, settings.seed)
    assignments, moved_clusters = move_unlabeled_clusters(
        assignments, clusters, filtered["uniprot_id"].unique()
    )
    split_frame = build_split_frame(
        assignments, clusters, settings.dataset_version, settings.seed
    )
    splits_path = output / "splits.parquet"
    pq.write_table(pa.Table.from_pandas(split_frame, preserve_index=False), splits_path)
    sizes = split_sizes(assignments)
    distribution = label_distribution(split_frame, filtered)
    (output / "label_distribution.json").write_text(
        json.dumps(distribution, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    timings["split_seconds"] = round(time.perf_counter() - step, 2)

    step = time.perf_counter()
    database_rows = write_splits_postgres(
        split_frame, settings.database_url, settings.dataset_version
    )
    timings["postgres_seconds"] = round(time.perf_counter() - step, 2)

    step = time.perf_counter()
    if settings.skip_leakage:
        leakage = {"threshold_identity": settings.min_identity, "pairs": {}, "hits": [], "total_leaks": 0}
        leakage["skipped"] = True
    else:
        leakage = run_leakage_check(settings, split_frame, proteins, runner)
        leakage["coverage"] = settings.coverage
    _write_leakage_report(output / "leakage_report.txt", leakage)
    for tmp_dir in (output / "leakage").glob("tmp_*"):
        shutil.rmtree(tmp_dir, ignore_errors=True)
    timings["leakage_seconds"] = round(time.perf_counter() - step, 2)

    warnings = []
    if moved_clusters:
        warnings.append(
            f"{len(moved_clusters)} cluster(s) without GO labels moved from train to val"
        )
    if missing:
        warnings.append(f"{len(missing)} ID(s) are not in the proteins table")
    if sizes["test"] < 20:
        warnings.append(f"test split has only {sizes['test']} proteins")
    for namespace in ("MF", "BP", "CC"):
        at_test = distribution["test"]["namespaces"].get(namespace, {}).get("proteins", 0)
        if at_test < 20:
            warnings.append(f"namespace {namespace} has {at_test} protein(s) with labels in test")
    if leakage["total_leaks"]:
        warnings.append(f"{leakage['total_leaks']} cross-split hit(s) over the threshold")

    metadata = {
        "dataset_version": settings.dataset_version,
        "seed": settings.seed,
        "ratios": settings.ratios,
        "min_identity": settings.min_identity,
        "coverage": settings.coverage,
        "coverage_mode": settings.coverage_mode,
        "mmseqs_version": mmseqs_version,
        "mmseqs_command": cluster_command,
        "clusters": len(set(clusters.values())),
        "proteins": len(split_frame),
        "split_sizes": sizes,
        "moved_unlabeled_clusters": len(moved_clusters),
        "drop_evidence": list(settings.drop_evidence),
        "labels_before": int(len(labels)),
        "labels_after": int(len(filtered)),
        "input_sha256": {
            "proteins.fasta": sha256_file(fasta_path),
            "splits.parquet": sha256_file(splits_path),
        },
        "split_checksum": sha256_text(
            "".join(f"{row.uniprot_id}:{row.split};" for row in split_frame.itertuples())
        ),
        "timings_seconds": timings,
        "leakage_total": leakage["total_leaks"],
        "warnings": warnings,
    }
    (output / "metadata.json").write_text(
        json.dumps(metadata, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # Keep the mmseqs work directory out of the delivered folder.
    tmp = output / "mmseqs" / "tmp"
    if tmp.exists() and not settings.clusters_tsv:
        shutil.rmtree(tmp, ignore_errors=True)

    return {
        "proteins": len(split_frame),
        "clusters": len(set(clusters.values())),
        "split_sizes": sizes,
        "labels_before": int(len(labels)),
        "labels_after": int(len(filtered)),
        "leakage_total": leakage["total_leaks"],
        "leakage_pairs": leakage["pairs"],
        "mmseqs_version": mmseqs_version,
        "database_rows": database_rows,
        "distribution": distribution,
        "timings": timings,
        "warnings": warnings,
        "duration_seconds": round(time.perf_counter() - started, 2),
        "output": str(output),
    }


__all__ = [
    "JobSettings",
    "MMseqsRunner",
    "load_ids",
    "load_labels",
    "load_proteins",
    "read_ids_file",
    "run",
    "run_leakage_check",
    "write_splits_postgres",
]
