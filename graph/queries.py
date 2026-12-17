"""Neighbor and subgraph queries on the JanusGraph PPI graph (PPD-14)."""

from __future__ import annotations

from typing import Iterable

from gremlin_python.process.graph_traversal import __
from gremlin_python.process.traversal import Order, P

from .client import open_traversal, server_url


def count_proteins(url: str | None = None) -> int:
    with open_traversal(url) as g:
        return int(g.V().count().next())


def count_edges(url: str | None = None) -> int:
    with open_traversal(url) as g:
        return int(g.E().count().next())


def neighbors_1(uid: str, limit: int = 20, url: str | None = None) -> list[dict]:
    """Return up to `limit` direct neighbors, highest STRING score first.

    A missing protein returns an empty list, not an error.
    Each row is {"uniprot_id", "gene_name", "score"}.
    """
    if limit is not None and limit < 1:
        raise ValueError("limit must be at least 1")
    with open_traversal(url) as g:
        traversal = (
            g.V()
            .has("uniprot_id", uid)
            .bothE("INTERACTS_WITH")
            .as_("e")
            .otherV()
            .as_("v")
            .order()
            .by(__.select("e").values("score"), Order.desc)
            .by(__.select("v").values("uniprot_id"), Order.asc)
        )
        if limit is not None:
            traversal = traversal.limit(limit)
        rows = (
            traversal.project("uniprot_id", "gene_name", "score")
            .by(__.select("v").values("uniprot_id"))
            .by(__.select("v").coalesce(__.values("gene_name"), __.constant("")))
            .by(__.select("e").values("score"))
            .toList()
        )
    return rows


def neighbors_2(uid: str, limit: int = 20, url: str | None = None) -> list[dict]:
    """Return unique second-hop neighbors, excluding the start protein.

    A protein connected to `uid` directly is also excluded: the result holds
    only proteins at distance 2. `score` is the highest edge score on the last
    hop into the protein. Results are sorted by score descending, then ID.
    """
    if limit is not None and limit < 1:
        raise ValueError("limit must be at least 1")
    with open_traversal(url) as g:
        hop1 = g.V().has("uniprot_id", uid).both("INTERACTS_WITH").values("uniprot_id").toList()
        if not hop1:
            return []
        excluded = {uid, *hop1}
        # Group by target on the server, then drop direct neighbors here.
        scores = (
            g.V()
            .has("uniprot_id", uid)
            .both("INTERACTS_WITH")
            .as_("mid")
            .bothE("INTERACTS_WITH")
            .as_("e")
            .otherV()
            .as_("v")
            .group()
            .by(__.select("v").values("uniprot_id"))
            .by(__.select("e").values("score").max_())
            .next()
        )
        ranked = sorted(
            ((target, int(score)) for target, score in scores.items() if target not in excluded),
            key=lambda item: (-item[1], item[0]),
        )
        if limit is not None:
            ranked = ranked[:limit]
        meta = _fetch_nodes(g, [target for target, _ in ranked]) if ranked else {}
    return [
        {
            "uniprot_id": target,
            "gene_name": meta.get(target, {}).get("gene_name", ""),
            "score": score,
        }
        for target, score in ranked
    ]


def subgraph(
    uids: Iterable[str] | None = None,
    hops: int = 1,
    url: str | None = None,
) -> dict:
    """Return nodes and edges around `uids` (an induced subgraph).

    `uids=None` returns the whole graph (useful for export in PPD-15).
    `hops` is the distance from the seed proteins (0 = seeds only).
    Nodes: [{"uniprot_id", "gene_name", "in_mvp"}], sorted by ID.
    Edges: [{"protein_a", "protein_b", "score"}], protein_a < protein_b.
    """
    if hops < 0:
        raise ValueError("hops must be at least 0")
    with open_traversal(url) as g:
        if uids is None:
            nodes: dict[str, dict] = {}
            for row in (
                g.V()
                .hasLabel("Protein")
                .project("uniprot_id", "gene_name", "in_mvp")
                .by(__.values("uniprot_id"))
                .by(__.coalesce(__.values("gene_name"), __.constant("")))
                .by(__.coalesce(__.values("in_mvp"), __.constant(False)))
                .toList()
            ):
                nodes[row["uniprot_id"]] = row
            edge_rows = (
                g.E()
                .hasLabel("INTERACTS_WITH")
                .project("protein_a", "protein_b", "score")
                .by(__.outV().values("uniprot_id"))
                .by(__.inV().values("uniprot_id"))
                .by(__.values("score"))
                .toList()
            )
            return {
                "nodes": [nodes[uid] for uid in sorted(nodes)],
                "edges": _rows_to_edges(edge_rows),
            }

        seeds = sorted({str(uid) for uid in uids})
        if not seeds:
            return {"nodes": [], "edges": []}
        nodes = _fetch_nodes(g, seeds)
        visited = set(nodes)
        frontier = set(nodes)
        for _ in range(hops):
            if not frontier:
                break
            rows = (
                g.V()
                .has("uniprot_id", P.within(*sorted(frontier)))
                .bothE("INTERACTS_WITH")
                .as_("e")
                .otherV()
                .as_("v")
                .project("uniprot_id", "gene_name", "in_mvp")
                .by(__.select("v").values("uniprot_id"))
                .by(__.select("v").coalesce(__.values("gene_name"), __.constant("")))
                .by(__.select("v").coalesce(__.values("in_mvp"), __.constant(False)))
                .toList()
            )
            new_nodes = {}
            for row in rows:
                uid = row["uniprot_id"]
                if uid not in nodes:
                    nodes[uid] = row
                if uid not in visited:
                    new_nodes[uid] = row
            visited.update(new_nodes)
            frontier = set(new_nodes)
        return _subgraph_result(g, nodes)


def _fetch_nodes(g, uids: list[str]) -> dict[str, dict]:
    rows = (
        g.V()
        .has("uniprot_id", P.within(*uids))
        .project("uniprot_id", "gene_name", "in_mvp")
        .by(__.values("uniprot_id"))
        .by(__.coalesce(__.values("gene_name"), __.constant("")))
        .by(__.coalesce(__.values("in_mvp"), __.constant(False)))
        .toList()
    )
    return {row["uniprot_id"]: row for row in rows}


def _subgraph_result(g, nodes: dict[str, dict]) -> dict:
    node_ids = sorted(nodes)
    edges: list[dict] = []
    if node_ids:
        rows = (
            g.V()
            .has("uniprot_id", P.within(*node_ids))
            .outE("INTERACTS_WITH")
            .as_("e")
            .inV()
            .has("uniprot_id", P.within(*node_ids))
            .as_("v")
            .project("protein_a", "protein_b", "score")
            .by(__.select("e").outV().values("uniprot_id"))
            .by(__.select("v").values("uniprot_id"))
            .by(__.select("e").values("score"))
            .toList()
        )
        edges = _rows_to_edges(rows)
    return {"nodes": [nodes[uid] for uid in node_ids], "edges": edges}


def _rows_to_edges(rows: list[dict]) -> list[dict]:
    seen: set[tuple[str, str]] = set()
    edges: list[dict] = []
    for row in rows:
        a, b = sorted((row["protein_a"], row["protein_b"]))
        if a == b or (a, b) in seen:
            continue
        seen.add((a, b))
        edges.append({"protein_a": a, "protein_b": b, "score": int(row["score"])})
    edges.sort(key=lambda edge: (edge["protein_a"], edge["protein_b"]))
    return edges
