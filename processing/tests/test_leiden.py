"""Tests for PPD-17 Leiden clustering, cluster stats and disease mapping."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import torch
from torch_geometric.data import Data

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from analysis.disease import (  # noqa: E402
    disease_flags,
    disease_ids_by_gene,
    load_disease_links,
    load_mim2gene,
)
from analysis.leiden import (  # noqa: E402
    CLUSTER_COLUMNS,
    STATS_COLUMNS,
    load_positive_labels,
    build_cluster_tables,
    build_graph,
    compute_edge_weights,
    detect_abnormal,
    leiden_clusters,
    louvain_clusters,
    relabel_clusters,
    run_pipeline,
    top_go_terms,
)


def _synthetic_graph():
    """Two K4 cliques joined by no edge, plus one isolated node (node 8)."""
    rng = np.random.default_rng(7)
    x = torch.from_numpy(rng.normal(size=(9, 4)).astype(np.float32))
    pairs = []
    for group in ((0, 1, 2, 3), (4, 5, 6, 7)):
        for i in range(len(group)):
            for j in range(i + 1, len(group)):
                pairs.append((group[i], group[j]))
    directed = []
    for a, b in sorted(pairs):
        directed.extend([(a, b), (b, a)])
    directed.sort()
    edge_index = torch.tensor(
        [[a for a, _ in directed], [b for _, b in directed]], dtype=torch.int64
    )
    edge_attr = torch.full((len(directed), 1), 0.8, dtype=torch.float32)
    node_index = pd.DataFrame(
        {
            "uniprot_id": [f"P{i}" for i in range(9)],
            "node_idx": list(range(9)),
            "split": ["train"] * 9,
            "in_mvp": [True] * 9,
        }
    )
    return x, edge_index, edge_attr, node_index


def _write_export(tmp_path: Path):
    x, edge_index, edge_attr, node_index = _synthetic_graph()
    directory = tmp_path / "exports" / "vtest-MF"
    directory.mkdir(parents=True)
    data = Data(
        x=x,
        edge_index=edge_index,
        edge_attr=edge_attr,
        y=torch.zeros((9, 0), dtype=torch.float32),
        num_nodes=9,
    )
    torch.save(data, directory / "ppi_graph.pt")
    node_index.to_parquet(directory / "node_index.parquet", index=False)
    (directory / "meta.json").write_text(
        json.dumps({"namespace": "MF", "embedding_dim": 4, "go_terms": []}), encoding="utf-8"
    )
    return tmp_path / "exports"


def _disease_files(tmp_path: Path):
    xml = tmp_path / "en_product6.xml"
    xml.write_text(
        """<?xml version="1.0" encoding="UTF-8"?>
<NJDBOR>
  <DisorderList count="1">
    <Disorder id=":1" class="Disorder">
      <Name lang="en">Test disease</Name>
      <DisorderGeneAssociationList count="2">
        <DisorderGeneAssociation id=":2" class="DisorderGeneAssociation">
          <Gene id=":3" class="Gene">
            <Name lang="en">gene zero</Name>
            <Smb>G0</Smb>
          </Gene>
        </DisorderGeneAssociation>
        <DisorderGeneAssociation id=":4" class="DisorderGeneAssociation">
          <Gene id=":5" class="Gene">
            <Name lang="en">gene one</Name>
            <Smb>G1</Smb>
          </Gene>
        </DisorderGeneAssociation>
      </DisorderGeneAssociationList>
      <OrphaCode>42</OrphaCode>
      <DisorderGroup id=":6" class="DisorderGroup"><Name lang="en">Disorder</Name></DisorderGroup>
    </Disorder>
    <Disorder id=":7" class="Disorder">
      <Name lang="en">Other disease</Name>
      <DisorderGeneAssociationList count="1">
        <DisorderGeneAssociation id=":8" class="DisorderGeneAssociation">
          <Gene id=":9" class="Gene"><Name lang="en">gene one</Name><Smb>G1</Smb></Gene>
        </DisorderGeneAssociation>
      </DisorderGeneAssociationList>
      <OrphaCode>43</OrphaCode>
      <DisorderGroup id=":10" class="DisorderGroup"><Name lang="en">Disorder</Name></DisorderGroup>
    </Disorder>
  </DisorderList>
</NJDBOR>
""",
        encoding="utf-8",
    )
    mim = tmp_path / "mim2gene.txt"
    mim.write_text(
        "# header\n100000\tgene\t1\tG0\tENSG0\n100001\tgene\t2\tG1\tENSG1\n"
        "200000\tphenotype\t\t\t\n",
        encoding="utf-8",
    )
    return xml, mim


def test_compute_edge_weights_formula_and_validation():
    x, edge_index, edge_attr, node_index = _synthetic_graph()
    frame = compute_edge_weights(x, edge_index, edge_attr, node_index, alpha=0.5)
    # 2 K4 cliques -> 6 + 6 undirected edges; isolated node adds no edge.
    assert len(frame) == 12
    assert list(frame.columns) == ["protein_a", "protein_b", "cosine", "score_norm", "weight"]
    assert frame["weight"].between(0, 1).all()
    assert np.isfinite(frame[["cosine", "score_norm", "weight"]].to_numpy()).all()
    expected = 0.5 * frame["cosine"] + 0.5 * frame["score_norm"]
    assert np.allclose(frame["weight"], expected, atol=1e-9)
    for alpha in (0.0, 1.0):
        weighted = compute_edge_weights(x, edge_index, edge_attr, node_index, alpha=alpha)
        if alpha == 0.0:
            assert np.allclose(weighted["weight"], weighted["score_norm"])
        else:
            assert np.allclose(weighted["weight"], weighted["cosine"])
    with pytest.raises(ValueError, match="alpha"):
        compute_edge_weights(x, edge_index, edge_attr, node_index, alpha=1.5)


def test_compute_edge_weights_rejects_zero_norm():
    x, edge_index, edge_attr, node_index = _synthetic_graph()
    x = x.clone()
    x[0] = 0.0
    with pytest.raises(ValueError, match="zero-norm"):
        compute_edge_weights(x, edge_index, edge_attr, node_index)


def test_build_graph_keeps_isolated_nodes():
    x, edge_index, edge_attr, node_index = _synthetic_graph()
    weights = compute_edge_weights(x, edge_index, edge_attr, node_index)
    graph = build_graph(node_index["uniprot_id"].tolist(), weights)
    assert graph.vcount() == 9
    assert graph.ecount() == 12
    assert graph.is_weighted()
    assert all(0.0 <= weight <= 1.0 for weight in graph.es["weight"])


def test_leiden_finds_two_cliques_and_is_deterministic():
    x, edge_index, edge_attr, node_index = _synthetic_graph()
    weights = compute_edge_weights(x, edge_index, edge_attr, node_index)
    graph = build_graph(node_index["uniprot_id"].tolist(), weights)
    first = leiden_clusters(graph, resolution=1.0, seed=3, n_runs=5)
    second = leiden_clusters(graph, resolution=1.0, seed=3, n_runs=5)
    assert first["membership"] == second["membership"]
    assert first["modularity"] == second["modularity"]
    assert first["seed"] == second["seed"]
    members = {}
    for node, cluster in enumerate(first["membership"]):
        members.setdefault(cluster, set()).add(node)
    groups = sorted((sorted(value) for value in members.values()), key=lambda g: (-len(g), g))
    assert groups == [[0, 1, 2, 3], [4, 5, 6, 7], [8]]
    assert first["modularity"] > 0.4
    louvain = louvain_clusters(graph, resolution=1.0, seed=3)
    assert louvain["n_clusters"] == 3
    assert louvain["modularity"] == pytest.approx(first["modularity"], abs=1e-4)


def test_leiden_invalid_parameters():
    x, edge_index, edge_attr, node_index = _synthetic_graph()
    graph = build_graph(node_index["uniprot_id"].tolist(), compute_edge_weights(x, edge_index, edge_attr, node_index))
    with pytest.raises(ValueError, match="resolution"):
        leiden_clusters(graph, resolution=0.0)
    with pytest.raises(ValueError, match="n_runs"):
        leiden_clusters(graph, n_runs=0)
    with pytest.raises(ValueError, match="seed"):
        leiden_clusters(graph, seed=-1)


def test_cluster_tables_missing_gene_name_and_true_labels():
    x, edge_index, edge_attr, node_index = _synthetic_graph()
    weights = compute_edge_weights(x, edge_index, edge_attr, node_index)
    graph = build_graph(node_index["uniprot_id"].tolist(), weights)
    memberships = relabel_clusters(leiden_clusters(graph)["membership"], node_index["uniprot_id"].tolist())
    gene_names = {"P0": "G0", "P1": "G1"}  # P2..P8 have no gene name
    labels = {"P0": {"GO:1", "GO:2"}, "P1": {"GO:1"}}
    disease_genes = {"G0": True, "G1": False}
    clusters, stats, p10 = build_cluster_tables(
        node_index, gene_names, weights, memberships, labels, disease_genes, {"G0": {"ORPHA:1"}}
    )
    assert list(clusters.columns) == CLUSTER_COLUMNS
    assert list(stats.columns) == STATS_COLUMNS
    assert len(clusters) == 9
    assert clusters.loc[clusters["uniprot_id"] == "P8", "gene_name"].iloc[0] == ""
    assert bool(clusters.loc[clusters["uniprot_id"] == "P2", "has_disease_gene"].iloc[0]) is False
    assert bool(clusters.loc[clusters["uniprot_id"] == "P0", "has_disease_gene"].iloc[0]) is True
    big = stats.sort_values("size", ascending=False).iloc[0]
    assert big["size"] == 4
    assert big["density"] == pytest.approx(1.0)
    assert big["top_go_terms"] == "GO:1 (2); GO:2 (1)"
    assert p10 == pytest.approx(1.0)
    assert top_go_terms(["P0"], {}) == ""


def test_load_positive_labels_filters_namespace_and_negatives(tmp_path):
    path = tmp_path / "labels.parquet"
    pd.DataFrame(
        {
            "uniprot_id": ["P0", "P0", "P0", "P1"],
            "go_id": ["GO:1", "GO:2", "GO:3", "GO:4"],
            "namespace": ["MF", "BP", "MF", "MF"],
            "is_negative": [False, False, True, False],
        }
    ).to_parquet(path, index=False)
    mf = load_positive_labels(path, namespace="MF")
    assert mf == {"P0": {"GO:1"}, "P1": {"GO:4"}}
    assert load_positive_labels(path, namespace="BP") == {"P0": {"GO:2"}}
    assert load_positive_labels(path) == {"P0": {"GO:1", "GO:2"}, "P1": {"GO:4"}}


def test_compute_edge_weights_rejects_bad_edge_inputs():
    x, edge_index, edge_attr, node_index = _synthetic_graph()
    asymmetric = edge_attr.clone()
    asymmetric[0, 0] = 0.1
    with pytest.raises(ValueError, match="two directions"):
        compute_edge_weights(x, edge_index, asymmetric, node_index)
    bad_range = edge_attr.clone()
    bad_range[0, 0] = 1.5
    with pytest.raises(ValueError, match="edge_attr score"):
        compute_edge_weights(x, edge_index, bad_range, node_index)
    duplicate = torch.cat([edge_index[:, :1], edge_index], dim=1)
    duplicate_attr = torch.cat([edge_attr[:1], edge_attr], dim=0)
    with pytest.raises(ValueError, match="duplicate directed"):
        compute_edge_weights(x, duplicate, duplicate_attr, node_index)
    shifted = node_index.copy()
    shifted["node_idx"] = shifted["node_idx"] + 1
    with pytest.raises(ValueError, match="node_idx"):
        compute_edge_weights(x, edge_index, edge_attr, shifted)


def test_build_graph_rejects_duplicate_and_unknown_edges():
    x, edge_index, edge_attr, node_index = _synthetic_graph()
    weights = compute_edge_weights(x, edge_index, edge_attr, node_index)
    duplicate = pd.concat([weights, weights.iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError, match="duplicate edge"):
        build_graph(node_index["uniprot_id"].tolist(), duplicate)
    unknown = weights.copy()
    unknown.loc[0, "protein_b"] = "UNKNOWN"
    with pytest.raises(ValueError, match="not a node"):
        build_graph(node_index["uniprot_id"].tolist(), unknown)


def test_graph_weight_validation_in_leiden_and_louvain():
    x, edge_index, edge_attr, node_index = _synthetic_graph()
    weights = compute_edge_weights(x, edge_index, edge_attr, node_index)
    graph = build_graph(node_index["uniprot_id"].tolist(), weights)
    graph.es[0]["weight"] = 1.5
    with pytest.raises(ValueError, match="weights must be finite and in"):
        leiden_clusters(graph)
    with pytest.raises(ValueError, match="weights must be finite and in"):
        louvain_clusters(graph)


def test_detect_abnormal_three_rules():
    stats = pd.DataFrame(
        [
            {"cluster_id": 0, "size": 10, "density": 1.0, "n_disease_genes": 3, "disease_ratio": 0.3, "top_go_terms": "", "is_abnormal": False, "reason": ""},
            {"cluster_id": 1, "size": 4, "density": 0.0, "n_disease_genes": 3, "disease_ratio": 0.75, "top_go_terms": "", "is_abnormal": False, "reason": ""},
            {"cluster_id": 2, "size": 5, "density": 1.0, "n_disease_genes": 5, "disease_ratio": 1.0, "top_go_terms": "", "is_abnormal": False, "reason": ""},
            {"cluster_id": 3, "size": 4, "density": 1.0, "n_disease_genes": 0, "disease_ratio": 0.0, "top_go_terms": "", "is_abnormal": False, "reason": ""},
            {"cluster_id": 4, "size": 4, "density": 1.0, "n_disease_genes": 0, "disease_ratio": 0.0, "top_go_terms": "", "is_abnormal": False, "reason": ""},
        ],
        columns=STATS_COLUMNS,
    )
    clusters = pd.DataFrame(
        [
            {"cluster_id": cid, "uniprot_id": f"P{cid}_{i}", "gene_name": f"G{cid}_{i}", "size_cluster": 5, "degree": 0, "has_disease_gene": True}
            for cid in range(5)
            for i in range(5)
        ],
        columns=CLUSTER_COLUMNS,
    )
    shared = {f"G2_{i}": {"ORPHA:9"} for i in range(5)}
    result, p10 = detect_abnormal(stats, clusters, shared)
    assert p10 == pytest.approx(0.4)
    reasons = dict(zip(result["cluster_id"], result["reason"]))
    flags = dict(zip(result["cluster_id"], result["is_abnormal"]))
    assert flags[0] and "size=10>=10" in reasons[0]
    assert flags[1] and "p10" in reasons[1]
    assert flags[2] and "ORPHA:9" in reasons[2]
    assert not flags[3] and not flags[4]


def test_disease_loading_and_flags(tmp_path):
    xml, mim = _disease_files(tmp_path)
    links, stats = load_disease_links(xml, mim)
    assert set(links["gene_name"]) == {"G0", "G1"}
    assert set(links["disease_id"]) == {"ORPHA:42", "ORPHA:43"}
    assert stats["disease_gene_count"] == 2
    assert stats["genes_with_omim_mim"] == 2
    g0 = links[links["gene_name"] == "G0"].iloc[0]
    assert g0["disease_name"] == "Test disease"
    assert g0["omim_gene_mim"] == "OMIM:100000"
    assert load_mim2gene(mim)["gene_name"].tolist() == ["G0", "G1"]
    flags = disease_flags(["g0", "G1", "", None], links)
    assert flags == {"G0": True, "G1": True, "": False}
    ids = disease_ids_by_gene(links)
    assert ids["G1"] == {"ORPHA:42", "ORPHA:43"}
    assert ids["G0"] == {"ORPHA:42"}


def test_run_pipeline_end_to_end(tmp_path):
    graph_root = _write_export(tmp_path)
    proteins = tmp_path / "proteins.parquet"
    pd.DataFrame(
        {
            "uniprot_id": [f"P{i}" for i in range(8)],
            "gene_name": ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7"],
        }
    ).to_parquet(proteins, index=False)
    labels = tmp_path / "labels.parquet"
    pd.DataFrame(
        {
            "uniprot_id": ["P0", "P0", "P1", "P2"],
            "go_id": ["GO:1", "GO:2", "GO:1", "GO:3"],
            "namespace": ["MF"] * 4,
            "is_negative": [False, False, False, True],
        }
    ).to_parquet(labels, index=False)
    xml, mim = _disease_files(tmp_path)
    result = run_pipeline(
        graph_root,
        version="vtest",
        namespace="MF",
        alpha=0.5,
        resolution=1.0,
        seed=0,
        n_runs=3,
        alphas=(0.0, 0.5, 1.0),
        proteins_path=proteins,
        labels_path=labels,
        disease_path=xml,
        mim2gene_path=mim,
        output_dir=tmp_path / "out",
        results_dir=tmp_path / "results",
        docs_dir=tmp_path / "docs",
        make_plot=True,
    )
    for name in ("clusters.parquet", "cluster_stats.parquet", "edge_weight.parquet", "abnormal_clusters.csv", "metadata.json"):
        assert (tmp_path / "out" / name).is_file(), name
    for name in ("leiden_comparison.csv", "leiden_comparison.md"):
        assert (tmp_path / "results" / name).is_file(), name
    assert (tmp_path / "docs" / "cluster_size_distribution.png").is_file()
    clusters = pd.read_parquet(tmp_path / "out" / "clusters.parquet")
    stats = pd.read_parquet(tmp_path / "out" / "cluster_stats.parquet")
    assert list(clusters.columns) == CLUSTER_COLUMNS
    assert list(stats.columns) == STATS_COLUMNS
    assert len(clusters) == 9
    assert int(stats["size"].sum()) == 9
    assert int(clusters["cluster_id"].nunique()) == len(stats)
    meta = json.loads((tmp_path / "out" / "metadata.json").read_text(encoding="utf-8"))
    assert meta["leiden"]["resolution"] == 1.0
    assert meta["leiden"]["n_runs"] == 3
    assert meta["leiden"]["seed"] == 0
    assert meta["weighting"]["alpha"] == 0.5
    comparison = pd.read_csv(tmp_path / "results" / "leiden_comparison.csv")
    assert len(comparison) == 6
    assert set(comparison["method"]) == {"leiden", "louvain"}
    assert result["metadata"]["leiden"]["n_clusters"] == len(stats)
