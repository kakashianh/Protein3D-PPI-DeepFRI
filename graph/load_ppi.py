"""Load STRING PPI edges into JanusGraph (PPD-14).

Usage (from the repository root, with the venv Python):
    python -m graph.load_ppi --limit 100      # quick test
    python -m graph.load_ppi                  # full load
    python -m graph.load_ppi --resume-from 100000 --limit 50000

The loader is idempotent: vertices are matched by uniprot_id through the unique
index, and an edge is added only if the pair has no INTERACTS_WITH edge yet.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    __package__ = "graph"

import pandas as pd

from .client import open_client, open_traversal, server_url

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "ingestion" / "data"
DEFAULT_EDGES = DATA_DIR / "interim" / "ppi_edges"
DEFAULT_PROTEINS = DATA_DIR / "interim" / "proteins"
DEFAULT_MVP = DATA_DIR / "processed" / "residues"
DEFAULT_BATCH_SIZE = 10000
VERTEX_LABEL = "Protein"
EDGE_LABEL = "INTERACTS_WITH"


def read_ppi_edges(path: Path) -> pd.DataFrame:
    files = sorted(Path(path).glob("part-*.parquet"))
    if not files:
        raise FileNotFoundError(f"no ppi_edges parquet files under {path}")
    frames = [pd.read_parquet(f, columns=["protein_a", "protein_b", "combined_score"]) for f in files]
    return pd.concat(frames, ignore_index=True)


def read_protein_meta(proteins_path: Path, mvp_path: Path | None) -> dict[str, tuple[str, bool]]:
    """Return uniprot_id -> (gene_name, in_mvp) for all proteins in PPD-6."""
    files = sorted(Path(proteins_path).glob("part-*.parquet"))
    if not files:
        raise FileNotFoundError(f"no proteins parquet files under {proteins_path}")
    frames = [pd.read_parquet(f, columns=["uniprot_id", "gene_name"]) for f in files]
    proteins = pd.concat(frames, ignore_index=True)
    mvp_ids: set[str] = set()
    if mvp_path is not None and Path(mvp_path).exists():
        for file in sorted(Path(mvp_path).rglob("*.parquet")):
            mvp_ids.update(pd.read_parquet(file, columns=["uniprot_id"])["uniprot_id"].astype(str))
    meta: dict[str, tuple[str, bool]] = {}
    for uniprot_id, gene_name in zip(proteins["uniprot_id"].astype(str), proteins["gene_name"]):
        name = "" if gene_name is None or pd.isna(gene_name) else str(gene_name).strip()
        meta[uniprot_id] = (name, uniprot_id in mvp_ids)
    return meta


def clean_edges(edges: pd.DataFrame) -> tuple[list[tuple[str, str, int]], dict]:
    """Normalize pairs (a < b), drop self-loops, remove duplicates (keep max score)."""
    df = edges[["protein_a", "protein_b", "combined_score"]].copy()
    df["protein_a"] = df["protein_a"].astype(str)
    df["protein_b"] = df["protein_b"].astype(str)
    self_loops = int((df["protein_a"] == df["protein_b"]).sum())
    df = df[df["protein_a"] != df["protein_b"]]
    swapped = df["protein_a"] > df["protein_b"]
    a = df["protein_a"].where(~swapped, df["protein_b"])
    b = df["protein_b"].where(~swapped, df["protein_a"])
    df = pd.DataFrame({"protein_a": a, "protein_b": b, "score": df["combined_score"].astype(int)})
    before = len(df)
    df = df.groupby(["protein_a", "protein_b"], as_index=False, sort=True)["score"].max()
    duplicates = before - len(df)
    records = [(str(r.protein_a), str(r.protein_b), int(r.score)) for r in df.itertuples(index=False)]
    return records, {"self_loops": self_loops, "duplicates": duplicates}


BATCH_SCRIPT = """
int createdV = 0
int createdE = 0
int skippedE = 0
def vmap = [:]
g.V().has('uniprot_id', within(vmeta.keySet())).toList().each { v -> vmap[v.value('uniprot_id')] = v }
vmeta.each { uid, info ->
    if (!vmap.containsKey(uid)) {
        def v = g.addV('Protein').property('uniprot_id', uid).property('gene_name', info[0]).property('in_mvp', info[1]).next()
        vmap[uid] = v
        createdV += 1
    }
}
edges.each { e ->
    def va = vmap[e[0]]
    def vb = vmap[e[1]]
    boolean exists = false
    def it = va.edges(org.apache.tinkerpop.gremlin.structure.Direction.OUT, 'INTERACTS_WITH').iterator()
    while (it.hasNext()) {
        if (it.next().inVertex().id() == vb.id()) { exists = true; break }
    }
    if (exists) {
        skippedE += 1
    } else {
        g.V(va).addE('INTERACTS_WITH').to(org.apache.tinkerpop.gremlin.process.traversal.dsl.graph.__.V(vb)).property('score', e[2]).iterate()
        createdE += 1
    }
}
graph.tx().commit()
[createdV, createdE, skippedE]
"""


def _batch_bindings(
    edges: list[tuple[str, str, int]], meta: dict[str, tuple[str, bool]]
) -> dict:
    """Pass the batch as Gremlin bindings so the Groovy script stays small."""
    vertices = sorted({uid for a, b, _ in edges for uid in (a, b)})
    return {
        "edges": [[a, b, int(score)] for a, b, score in edges],
        "vmeta": {
            uid: [meta.get(uid, ("", False))[0], bool(meta.get(uid, ("", False))[1])]
            for uid in vertices
        },
    }


def load_ppi(
    url: str | None = None,
    edges_path: Path = DEFAULT_EDGES,
    proteins_path: Path = DEFAULT_PROTEINS,
    mvp_path: Path | None = DEFAULT_MVP,
    batch_size: int = DEFAULT_BATCH_SIZE,
    limit: int | None = None,
    resume_from: int = 0,
    log=print,
) -> dict:
    if batch_size < 1:
        raise ValueError("batch_size must be at least 1")
    if limit is not None and limit < 0:
        raise ValueError("limit must not be negative")
    if resume_from < 0:
        raise ValueError("resume_from must not be negative")

    started = time.monotonic()
    raw_edges = read_ppi_edges(edges_path)
    source_edges = len(raw_edges)
    edges, skipped = clean_edges(raw_edges)
    meta = read_protein_meta(proteins_path, mvp_path)
    total_clean = len(edges)
    if resume_from > total_clean:
        resume_from = total_clean
    end = total_clean if limit is None else min(total_clean, resume_from + limit)
    selected = edges[resume_from:end]
    log(
        f"source edges={source_edges} self_loops={skipped['self_loops']} "
        f"duplicates={skipped['duplicates']} clean={total_clean} "
        f"resume_from={resume_from} to_load={len(selected)}"
    )

    vertices_created = 0
    edges_created = 0
    edges_skipped_existing = 0
    batches = 0
    with open_client(url) as client:
        for offset in range(0, len(selected), batch_size):
            batch = selected[offset : offset + batch_size]
            result = client.submit(BATCH_SCRIPT, _batch_bindings(batch, meta)).all().result()
            created_v, created_e, skipped_e = (int(v) for v in result)
            vertices_created += created_v
            edges_created += created_e
            edges_skipped_existing += skipped_e
            batches += 1
            log(
                f"batch {batches}: edges={len(batch)} vertices+={created_v} edges+={created_e} "
                f"existing_skipped={skipped_e} total_vertices+={vertices_created} "
                f"total_edges+={edges_created} elapsed={time.monotonic() - started:.1f}s"
            )
    elapsed = time.monotonic() - started
    stats = {
        "source_edges": source_edges,
        "skipped_self_loops": skipped["self_loops"],
        "skipped_duplicates": skipped["duplicates"],
        "clean_edges": total_clean,
        "resume_from": resume_from,
        "requested": len(selected),
        "batches": batches,
        "vertices_created": vertices_created,
        "edges_created": edges_created,
        "edges_skipped_existing": edges_skipped_existing,
        "elapsed_seconds": round(elapsed, 2),
    }
    with open_traversal(url) as g:
        stats["graph_vertices"] = int(g.V().count().next())
        stats["graph_edges"] = int(g.E().count().next())
    log(f"done: {json.dumps(stats)}")
    return stats


def main() -> int:
    parser = argparse.ArgumentParser(description="Load PPI edges into JanusGraph (PPD-14).")
    parser.add_argument("--url", default=server_url())
    parser.add_argument("--edges", type=Path, default=DEFAULT_EDGES)
    parser.add_argument("--proteins", type=Path, default=DEFAULT_PROTEINS)
    parser.add_argument("--mvp", type=Path, default=DEFAULT_MVP)
    parser.add_argument("--batch-size", type=int, default=DEFAULT_BATCH_SIZE)
    parser.add_argument("--limit", type=int, default=None, help="load at most N edges")
    parser.add_argument("--resume-from", type=int, default=0, help="skip the first N clean edges")
    parser.add_argument("--json", action="store_true", help="print only the final stats as JSON")
    args = parser.parse_args()
    log = (lambda *a, **k: None) if args.json else print
    stats = load_ppi(
        url=args.url,
        edges_path=args.edges,
        proteins_path=args.proteins,
        mvp_path=args.mvp,
        batch_size=args.batch_size,
        limit=args.limit,
        resume_from=args.resume_from,
        log=log,
    )
    if args.json:
        print(json.dumps(stats))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
