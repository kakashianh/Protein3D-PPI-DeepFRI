"""PPD-9: MMseqs2 clustering and leakage-free train/val/test splits.

Pure helpers: build FASTA, read the ``easy-cluster`` TSV, assign whole clusters
to splits, filter GO evidence codes and read ``easy-search`` alignments.
"""

from __future__ import annotations

import hashlib
import itertools
import random
from collections import Counter
from pathlib import Path
from typing import Iterable, Mapping, Sequence

SPLIT_NAMES = ("train", "val", "test")
DEFAULT_RATIOS = {"train": 0.8, "val": 0.1, "test": 0.1}
DEFAULT_DROP_EVIDENCE = ("IEA",)
DEFAULT_MIN_IDENTITY = 0.3
DEFAULT_COVERAGE = 0.8
DEFAULT_COVERAGE_MODE = 0
DEFAULT_NAMESPACES = ("MF", "BP", "CC")

SPLIT_COLUMNS = ["uniprot_id", "cluster_id", "split", "dataset_version", "seed"]


def write_fasta(records: Iterable[tuple[str, str]], path: Path) -> int:
    """Write ``(uniprot_id, sequence)`` pairs to FASTA and return the count."""

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    kept = 0
    with path.open("w", encoding="ascii", newline="\n") as handle:
        for uniprot_id, sequence in records:
            seq = (sequence or "").strip().upper()
            if not seq:
                continue
            handle.write(f">{uniprot_id}\n")
            for start in range(0, len(seq), 60):
                handle.write(seq[start : start + 60] + "\n")
            kept += 1
    return kept


def parse_clusters(path: Path) -> dict[str, str]:
    """Read the representative/member TSV written by ``mmseqs easy-cluster``."""

    clusters: dict[str, str] = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        value = line.strip()
        if not value:
            continue
        fields = value.split("\t")
        if len(fields) < 2:
            raise ValueError(f"cluster line needs two columns: {line!r}")
        cluster_id, member = fields[0].strip(), fields[1].strip()
        if not cluster_id or not member:
            raise ValueError(f"empty cluster field in: {line!r}")
        if member in clusters:
            raise ValueError(f"{member} appears in two clusters")
        clusters[member] = cluster_id
    return clusters


def group_clusters(clusters: Mapping[str, str]) -> dict[str, list[str]]:
    """Group members by cluster ID, each group sorted by UniProt ID."""

    groups: dict[str, list[str]] = {}
    for member, cluster_id in clusters.items():
        groups.setdefault(cluster_id, []).append(member)
    return {cluster_id: sorted(members) for cluster_id, members in groups.items()}


def normalize_ratios(ratios: Mapping[str, float] | None = None) -> dict[str, float]:
    """Check the split names and scale the ratios to sum to 1."""

    chosen = dict(ratios or DEFAULT_RATIOS)
    if set(chosen) != set(SPLIT_NAMES):
        raise ValueError(f"ratios need exactly {SPLIT_NAMES}, got {sorted(chosen)}")
    if any(value < 0 for value in chosen.values()):
        raise ValueError("ratios must not be negative")
    total = float(sum(chosen.values()))
    if total <= 0:
        raise ValueError("ratios must have a positive sum")
    return {name: chosen[name] / total for name in SPLIT_NAMES}


def assign_splits(
    clusters: Mapping[str, str],
    ratios: Mapping[str, float] | None = None,
    seed: int = 0,
) -> dict[str, str]:
    """Assign every cluster to one split and return ``member -> split``.

    Clusters go to the split that is furthest below its target protein count.
    All members of a cluster get the same split, so no cluster is cut.
    Equal-size clusters are shuffled with ``seed`` before the greedy pass.
    """

    fractions = normalize_ratios(ratios)
    groups = group_clusters(clusters)
    total = sum(len(members) for members in groups.values())
    if total == 0:
        return {}

    targets = {name: fractions[name] * total for name in SPLIT_NAMES}
    counts = {name: 0 for name in SPLIT_NAMES}

    ordered = sorted(groups.items(), key=lambda item: (-len(item[1]), item[0]))
    rng = random.Random(seed)
    blocks: list[tuple[str, list[str]]] = []
    for _, chunk in itertools.groupby(ordered, key=lambda item: len(item[1])):
        block = list(chunk)
        rng.shuffle(block)
        blocks.extend(block)

    assignments: dict[str, str] = {}
    for cluster_id, members in blocks:
        split = max(
            SPLIT_NAMES,
            key=lambda name: (targets[name] - counts[name], -SPLIT_NAMES.index(name)),
        )
        counts[split] += len(members)
        for member in members:
            assignments[member] = split
    return assignments


def move_unlabeled_clusters(
    assignments: Mapping[str, str],
    clusters: Mapping[str, str],
    labeled_ids: Iterable[str],
    from_split: str = "train",
    to_split: str = "val",
) -> tuple[dict[str, str], list[str]]:
    """Move clusters that have no GO label left out of ``train``.

    A cluster moves as a whole, so it stays inside one split. Returns the new
    assignments and the cluster IDs that moved.
    """

    labeled = set(labeled_ids)
    groups = group_clusters(clusters)
    updated = dict(assignments)
    moved: list[str] = []
    for cluster_id, members in groups.items():
        if any(member in labeled for member in members):
            continue
        if updated.get(members[0]) == from_split:
            moved.append(cluster_id)
            for member in members:
                updated[member] = to_split
    return updated, sorted(moved)


def build_split_frame(
    assignments: Mapping[str, str],
    clusters: Mapping[str, str],
    dataset_version: str,
    seed: int,
):
    """Return the ``splits`` table as a pandas frame."""

    import pandas as pd

    rows = [
        {
            "uniprot_id": uniprot_id,
            "cluster_id": clusters[uniprot_id],
            "split": split,
            "dataset_version": dataset_version,
            "seed": int(seed),
        }
        for uniprot_id, split in sorted(assignments.items())
    ]
    frame = pd.DataFrame(rows, columns=SPLIT_COLUMNS)
    frame["uniprot_id"] = frame["uniprot_id"].astype("string")
    frame["cluster_id"] = frame["cluster_id"].astype("string")
    frame["split"] = frame["split"].astype("string")
    frame["dataset_version"] = frame["dataset_version"].astype("string")
    frame["seed"] = frame["seed"].astype("int32")
    return frame


def filter_labels(frame, drop_evidence: Sequence[str] = DEFAULT_DROP_EVIDENCE):
    """Drop rows with the given evidence codes and add an ``ipi_flag`` column.

    ``IPI`` rows are kept; the flag marks them for the ablation in PPD-19.
    """

    codes = {str(code).upper() for code in drop_evidence}
    evidence = frame["evidence_code"].fillna("").astype(str).str.upper()
    keep = ~evidence.isin(codes)
    filtered = frame[keep].copy()
    filtered["ipi_flag"] = evidence[keep].eq("IPI")
    return filtered


def label_distribution(
    splits,
    labels,
    namespaces: Sequence[str] = DEFAULT_NAMESPACES,
) -> dict:
    """Count proteins, annotations and GO terms per split and namespace."""

    merged = splits[["uniprot_id", "split"]].merge(
        labels[["uniprot_id", "go_id", "namespace"]].drop_duplicates(),
        on="uniprot_id",
        how="inner",
    )
    report: dict = {}
    for split in SPLIT_NAMES:
        part = merged[merged["split"] == split]
        per_namespace = {}
        for name in namespaces:
            scoped = part[part["namespace"] == name]
            per_namespace[name] = {
                "proteins": int(scoped["uniprot_id"].nunique()),
                "annotations": int(len(scoped)),
                "terms": int(scoped["go_id"].nunique()),
            }
        report[split] = {
            "proteins": int(splits["split"].eq(split).sum()),
            "annotations": int(len(part)),
            "namespaces": per_namespace,
        }
    return report


def read_m8(path: Path) -> list[dict]:
    """Read ``mmseqs easy-search`` output (BLAST tabular, 12 columns)."""

    rows: list[dict] = []
    if not Path(path).exists():
        return rows
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 12:
            continue
        try:
            rows.append(
                {
                    "query": fields[0],
                    "target": fields[1],
                    "identity": float(fields[2]),
                    "alnlen": int(fields[3]),
                    "qstart": int(fields[6]),
                    "qend": int(fields[7]),
                    "evalue": float(fields[10]),
                }
            )
        except ValueError:
            continue
    return rows


def leakage_hits(
    rows: Iterable[dict],
    lengths: Mapping[str, int],
    min_identity: float = DEFAULT_MIN_IDENTITY,
    min_coverage: float | None = DEFAULT_COVERAGE,
) -> list[dict]:
    """Keep alignment rows that pass the identity and query-coverage limits."""

    hits: list[dict] = []
    for row in rows:
        if row["identity"] < min_identity:
            continue
        length = lengths.get(row["query"]) or 0
        coverage = (row["qend"] - row["qstart"] + 1) / length if length else 0.0
        if min_coverage is not None and coverage < min_coverage:
            continue
        hits.append({**row, "coverage": round(coverage, 3)})
    return hits


def split_sizes(assignments: Mapping[str, str]) -> dict[str, int]:
    """Return the protein count per split, in ``SPLIT_NAMES`` order."""

    counts = Counter(assignments.values())
    return {name: counts.get(name, 0) for name in SPLIT_NAMES}


def sha256_file(path: Path) -> str:
    """Return the SHA-256 hex digest of a file."""

    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_text(text: str) -> str:
    """Return the SHA-256 hex digest of a text value."""

    return hashlib.sha256(text.encode("utf-8")).hexdigest()


__all__ = [
    "DEFAULT_COVERAGE",
    "DEFAULT_COVERAGE_MODE",
    "DEFAULT_DROP_EVIDENCE",
    "DEFAULT_MIN_IDENTITY",
    "DEFAULT_NAMESPACES",
    "DEFAULT_RATIOS",
    "SPLIT_COLUMNS",
    "SPLIT_NAMES",
    "assign_splits",
    "build_split_frame",
    "filter_labels",
    "group_clusters",
    "label_distribution",
    "leakage_hits",
    "move_unlabeled_clusters",
    "normalize_ratios",
    "parse_clusters",
    "read_m8",
    "sha256_file",
    "sha256_text",
    "split_sizes",
    "write_fasta",
]
