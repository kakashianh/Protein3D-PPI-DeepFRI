"""Tests for PPD-22 therapeutics: toxicity, DTI and screening helpers."""

from __future__ import annotations

import json
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from therapeutics import common, dti, metrics, screening, toxicity  # noqa: E402


def _atom_line(serial, name, resname, res_seq, x, y, z, element):
    line = list(" " * 80)
    line[0:6] = "ATOM  "
    line[6:11] = f"{serial:5d}"
    line[12:16] = f"{name:<4}"
    line[17:20] = f"{resname:>3}"
    line[21] = "A"
    line[22:26] = f"{res_seq:4d}"
    line[30:38] = f"{x:8.3f}"
    line[38:46] = f"{y:8.3f}"
    line[46:54] = f"{z:8.3f}"
    line[76:78] = f"{element:>2}"
    return "".join(line)


def _mini_pdb(tmp_path: Path) -> Path:
    lines = [
        _atom_line(1, "N", "MET", 789, 1.0, 2.0, 3.0, "N"),
        _atom_line(2, "CA", "MET", 790, 2.0, 4.0, 6.0, "C"),
        _atom_line(3, "CA", "LEU", 793, 4.0, 6.0, 10.0, "C"),
        _atom_line(4, "H", "LEU", 793, 9.0, 9.0, 9.0, "H"),
    ]
    path = tmp_path / "mini.pdb"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_parse_tsv_and_filter_sequences():
    rows = common.parse_tsv("Entry\tSequence\nP1\tMKV\nP2\t\n")
    assert rows[0]["Entry"] == "P1" and rows[1]["Sequence"] == ""
    with pytest.raises(ValueError, match="no 'Sequence'"):
        common.parse_tsv("Entry\tGene\nP1\tX")
    with pytest.raises(ValueError, match="empty"):
        common.parse_tsv("")

    valid = "ACDEFG" * 8
    frame = pd.DataFrame(
        {
            "uniprot_id": ["P1", "P2", "P3", "P1"],
            "sequence": [valid, "M" * 10, "ACDEB" * 7, valid],
        }
    )
    cleaned = toxicity.filter_sequences(frame, min_len=35, max_len=60)
    assert cleaned["uniprot_id"].tolist() == ["P1"]
    assert cleaned["sequence"].tolist() == [valid]
    with pytest.raises(ValueError, match="length range"):
        toxicity.filter_sequences(frame, min_len=60, max_len=35)
    with pytest.raises(ValueError, match="no valid sequence"):
        toxicity.filter_sequences(pd.DataFrame({"uniprot_id": ["P1"], "sequence": ["M"]}))


def test_split_labels_deterministic_and_stratified():
    rows = [("P%03d" % index, 1) for index in range(20)]
    rows += [("N%03d" % index, 0) for index in range(20, 40)]
    frame = pd.DataFrame(rows, columns=["uniprot_id", "label"])
    first = toxicity.split_labels(frame, 0.2, 0.2, seed=0)
    assert first["uniprot_id"].is_unique and len(first) == 40
    assert set(first["split"]) == {"train", "val", "test"}
    for split in ("train", "val", "test"):
        subset = first[first["split"] == split]
        assert set(subset["label"]) == {0, 1}
    shuffled = frame.sample(frac=1.0, random_state=7)
    second = toxicity.split_labels(shuffled, 0.2, 0.2, seed=0)
    merged = first.merge(second, on="uniprot_id", suffixes=("_a", "_b"))
    assert (merged["split_a"] == merged["split_b"]).all()
    with pytest.raises(ValueError, match="< 1"):
        toxicity.split_labels(frame, 0.6, 0.5)
    with pytest.raises(ValueError, match="duplicate"):
        toxicity.split_labels(pd.concat([frame, frame.iloc[:1]]), 0.2, 0.2)
    with pytest.raises(ValueError, match="both classes"):
        toxicity.split_labels(frame[frame["label"] == 1], 0.2, 0.2)


def test_binary_and_regression_metrics():
    y_true = np.array([0, 0, 1, 1])
    y_score = np.array([0.1, 0.2, 0.8, 0.9])
    result = metrics.binary_metrics(y_true, y_score)
    assert result["aupr"] == pytest.approx(1.0)
    assert result["roc_auc"] == pytest.approx(1.0)
    assert result["fmax"] == pytest.approx(1.0)
    assert result["f1"] == pytest.approx(1.0)
    reversed_result = metrics.binary_metrics(y_true, 1.0 - y_score)
    assert reversed_result["roc_auc"] == pytest.approx(0.0)
    assert result["n"] == 4

    regression = metrics.regression_metrics([1, 2, 3], [1.5, 2.5, 3.5])
    assert regression["rmse"] == pytest.approx(0.5)
    assert regression["mae"] == pytest.approx(0.5)
    assert regression["pearson"] == pytest.approx(1.0)
    constant = metrics.regression_metrics([1, 2, 3], [2, 2, 2])
    assert np.isnan(constant["pearson"])
    with pytest.raises(ValueError, match="non-finite"):
        metrics.binary_metrics([0, 1], [0.2, float("nan")])
    with pytest.raises(ValueError, match="shape"):
        metrics.binary_metrics([0, 1], [0.2, 0.3, 0.4])
    with pytest.raises(ValueError, match="empty"):
        metrics.regression_metrics([], [])


def test_toxicity_mlp_trains_and_checkpoint_roundtrip(tmp_path):
    rng = np.random.default_rng(0)
    x = rng.normal(size=(90, 12)).astype(np.float32)
    y = ((x[:, 0] + 0.5 * x[:, 1]) > 0).astype(int)
    run = toxicity.train_mlp(
        x[:60],
        y[:60],
        x[60:75],
        y[60:75],
        dim=12,
        hidden=16,
        dropout=0.0,
        lr=0.01,
        epochs=80,
        patience=80,
        batch_size=16,
        seed=0,
    )
    assert run["val_aupr"] > 0.7
    scores = toxicity.predict_toxicity(run["model"], x[75:])
    assert scores.shape == (15,)
    assert scores.min() >= 0.0 and scores.max() <= 1.0
    assert metrics.binary_metrics(y[75:], scores)["roc_auc"] > 0.7

    meta = {"dim": 12, "hidden": 16, "dropout": 0.0, "threshold": 0.5}
    path = tmp_path / "toxicity.pt"
    toxicity.save_checkpoint(path, run["model"], meta)
    loaded, loaded_meta = toxicity.load_checkpoint(path)
    assert loaded_meta["dim"] == 12
    reloaded = toxicity.predict_toxicity(loaded, x[75:])
    assert np.allclose(scores, reloaded, atol=1e-6)
    with pytest.raises(FileNotFoundError, match="missing checkpoint"):
        toxicity.load_checkpoint(tmp_path / "missing.pt")
    with pytest.raises(ValueError, match="lr"):
        toxicity.train_mlp(x[:10], y[:10], x[10:15], y[10:15], dim=12, hidden=8, dropout=0.0, lr=0.0)


def test_morgan_fingerprint_shape_and_invalid():
    aspirin = "CC(=O)Oc1ccccc1C(=O)O"
    fp = dti.morgan_fingerprint(aspirin, radius=2, bits=256)
    assert fp.shape == (256,)
    assert set(np.unique(fp)).issubset({0.0, 1.0})
    assert fp.sum() > 0
    assert np.array_equal(fp, dti.morgan_fingerprint(aspirin, radius=2, bits=256))
    ibuprofen = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"
    assert not np.array_equal(fp, dti.morgan_fingerprint(ibuprofen, radius=2, bits=256))
    with pytest.raises(ValueError, match="invalid SMILES"):
        dti.morgan_fingerprint("not_a_smiles")
    with pytest.raises(ValueError, match="empty"):
        dti.morgan_fingerprint("")
    with pytest.raises(ValueError, match="bits"):
        dti.morgan_fingerprint("CCO", bits=0)
    matrix = dti.fingerprint_matrix([aspirin, ibuprofen], radius=2, bits=64)
    assert matrix.shape == (2, 64)


def test_load_davis_and_build_pairs(tmp_path):
    directory = tmp_path / "davis"
    directory.mkdir()
    (directory / "ligands_can.txt").write_text(json.dumps({"10": "CCO", "20": "CCN"}))
    (directory / "proteins.txt").write_text(json.dumps({"T1": "ACDEFGHIK", "T2": "MNPQRSTVW"}))
    # Kd in nM -> pKd: 1000->6, 1->9, 10000->5, 0.1->10.
    with (directory / "Y").open("wb") as handle:
        pickle.dump(np.array([[1000.0, 10000.0], [1.0, 0.1]]), handle)

    pairs = dti.build_dti_pairs(directory, active_threshold=7.0)
    assert list(pairs.columns) == dti.PAIR_COLUMNS
    assert len(pairs) == 4
    by_key = pairs.set_index(["drug_id", "target_id"])
    assert by_key.loc[("10", "T1"), "pkd"] == pytest.approx(6.0)
    assert by_key.loc[("10", "T1"), "label"] == 0
    assert by_key.loc[("10", "T2"), "pkd"] == pytest.approx(5.0)
    assert by_key.loc[("10", "T2"), "label"] == 0
    assert by_key.loc[("20", "T1"), "pkd"] == pytest.approx(9.0)
    assert by_key.loc[("20", "T1"), "label"] == 1
    assert by_key.loc[("20", "T2"), "pkd"] == pytest.approx(10.0)
    np.testing.assert_allclose(dti.kd_to_pkd(np.array([10.0, 10000.0])), [8.0, 5.0])
    with pytest.raises(ValueError, match="positive"):
        dti.kd_to_pkd([0.0])
    with pytest.raises(ValueError, match="finite"):
        dti.kd_to_pkd([np.nan])

    limited = dti.build_dti_pairs(directory, active_threshold=7.0, max_targets=1)
    assert set(limited["target_id"]) == {"T1"}
    with pytest.raises(ValueError, match="max_targets"):
        dti.build_dti_pairs(directory, max_targets=0)

    bad = tmp_path / "bad"
    bad.mkdir()
    (bad / "ligands_can.txt").write_text(json.dumps({"10": "CCO"}))
    (bad / "proteins.txt").write_text(json.dumps({"T1": "ACDEFGHIK"}))
    with (bad / "Y").open("wb") as handle:
        pickle.dump(np.array([[10.0, 20.0]]), handle)
    with pytest.raises(ValueError, match="does not match"):
        dti.load_davis_raw(bad)


def test_dti_split_and_model_roundtrip(tmp_path):
    rows = [
        {"drug_id": f"D{drug}", "target_id": f"T{target}"}
        for target in range(10)
        for drug in range(2)
    ]
    frame = pd.DataFrame(rows)
    out = dti.split_dti(frame, 0.2, 0.2, seed=0, mode="target")
    assert set(out["split"]) == {"train", "val", "test"}
    train_targets = set(out.loc[out["split"] == "train", "target_id"])
    for split in ("val", "test"):
        assert not set(out.loc[out["split"] == split, "target_id"]) & train_targets
    again = dti.split_dti(frame, 0.2, 0.2, seed=0, mode="target")
    assert out["split"].tolist() == again["split"].tolist()
    pairs = dti.split_dti(frame, 0.2, 0.2, seed=1, mode="pair")
    assert len(pairs) == len(frame) and set(pairs["split"]) == {"train", "val", "test"}
    with pytest.raises(ValueError, match="mode"):
        dti.split_dti(frame, 0.2, 0.2, mode="drug")

    rng = np.random.default_rng(1)
    model = dti.DTINet(8, 16, 16, 0.0)
    protein = rng.normal(size=(5, 8)).astype(np.float32)
    drug = rng.normal(size=(5, 16)).astype(np.float32)
    predicted = dti.predict_pkd(model, protein, drug)
    assert predicted.shape == (5,) and np.isfinite(predicted).all()
    meta = {"protein_dim": 8, "drug_dim": 16, "hidden": 16, "dropout": 0.0, "threshold": 7.0}
    path = tmp_path / "dti.pt"
    dti.save_checkpoint(path, model, meta)
    loaded, loaded_meta = dti.load_checkpoint(path)
    assert loaded_meta["threshold"] == 7.0
    assert np.allclose(predicted, dti.predict_pkd(loaded, protein, drug), atol=1e-6)
    with pytest.raises(ValueError, match="same length"):
        dti.predict_pkd(model, protein[:2], drug)
    with pytest.raises(FileNotFoundError, match="missing checkpoint"):
        dti.load_checkpoint(tmp_path / "missing.pt")


def test_pocket_center_and_parse_vina_affinity(tmp_path):
    pdb = _mini_pdb(tmp_path)
    assert screening.pocket_center(pdb, 790, 793) == (3.0, 5.0, 8.0)
    with pytest.raises(ValueError, match="no heavy atoms"):
        screening.pocket_center(pdb, 800, 810)
    with pytest.raises(ValueError, match="residue_end"):
        screening.pocket_center(pdb, 793, 790)

    assert screening.parse_vina_affinity(
        "MODEL 1\nREMARK VINA RESULT:    -8.2      0.000      0.000\n"
    ) == pytest.approx(-8.2)
    assert screening.parse_vina_affinity(
        "mode | affinity\n   1       -7.5      0.000      0.000\n"
    ) == pytest.approx(-7.5)
    with pytest.raises(ValueError, match="no Vina affinity"):
        screening.parse_vina_affinity("nothing here")


def test_rank_results_sorts_and_ties():
    table = screening.rank_results(
        [
            {"drug_name": "b", "affinity_kcal_mol": -7.0},
            {"drug_name": "a", "affinity_kcal_mol": -7.0},
            {"drug_name": "c", "affinity_kcal_mol": -9.5},
        ]
    )
    assert table["drug_name"].tolist() == ["c", "a", "b"]
    assert table["rank"].tolist() == [1, 2, 3]
    with pytest.raises(ValueError, match="no docking results"):
        screening.rank_results([])
    with pytest.raises(ValueError, match="no 'affinity_kcal_mol' column"):
        screening.rank_results([{"drug_name": "a"}])


def test_download_file_and_ensure_vina_reuse(tmp_path):
    path = tmp_path / "cached.bin"
    path.write_bytes(b"abc")
    info = common.download_file("http://example.invalid/x", path)
    assert info["downloaded"] is False and info["bytes"] == 3

    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    name = "vina.exe" if os.name == "nt" else "vina"
    (bin_dir / name).write_bytes(b"x")
    assert screening.ensure_vina(bin_dir, "") == bin_dir / name
    with pytest.raises(screening.ScreeningError, match="download URL"):
        screening.ensure_vina(tmp_path / "empty", "")


class _FakeResponse:
    status_code = 200

    def json(self):
        return {"PropertyTable": {"Properties": [{"ConnectivitySMILES": "CCO"}]}}


class _FakeSession:
    def __init__(self):
        self.calls = 0

    def get(self, url, timeout=60):
        self.calls += 1
        return _FakeResponse()


def test_fetch_drug_smiles_caches_results(tmp_path):
    cache = tmp_path / "drug_smiles.json"
    session = _FakeSession()
    result = screening.fetch_drug_smiles(["ethanol"], cache, session=session, pause=0.0)
    assert result == {"ethanol": "CCO"}
    assert session.calls == 1 and cache.is_file()
    second_session = _FakeSession()
    again = screening.fetch_drug_smiles(["ethanol"], cache, session=second_session, pause=0.0)
    assert again == result and second_session.calls == 0


def test_run_screening_orchestration(tmp_path, monkeypatch):
    pdb = _mini_pdb(tmp_path)

    def fake_fetch(uniprot_id, dest_dir, force=False, session=None):
        path = Path(dest_dir) / f"{uniprot_id}.pdb"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(pdb.read_text(encoding="utf-8"), encoding="utf-8")
        return {
            "path": str(path),
            "model_entity_id": "AF-TEST-F1",
            "latest_version": 6,
            "global_plddt": 80.0,
        }

    def fake_receptor(pdb_path, pdbqt_path, obabel_exe, force=False, timeout=180):
        target = Path(pdbqt_path)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text("ATOM      1  C   MET A 790       0.000   0.000   0.000\n", encoding="utf-8")
        return {"path": str(target), "atoms": 1, "prepared": True}

    def fake_ligand(smiles, pdbqt_path, obabel_exe, force=False, timeout=180):
        target = Path(pdbqt_path)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text("ROOT\nATOM      1  C   UNL     1       0.000   0.000   0.000\nENDROOT\n", encoding="utf-8")
        return {"path": str(target), "prepared": True}

    affinities = {"drug_a": -7.0, "drug_b": -9.0, "drug_c": -5.0}

    def fake_vina(vina_exe, receptor_pdbqt, ligand_pdbqt, out_pdbqt, center, box_size, **kwargs):
        name = Path(ligand_pdbqt).stem
        if name == "drug_b":
            raise screening.DockingError("boom")
        return {"affinity": affinities[name], "output": str(out_pdbqt)}

    monkeypatch.setattr(screening, "fetch_alphafold_structure", fake_fetch)
    monkeypatch.setattr(screening, "prepare_receptor", fake_receptor)
    monkeypatch.setattr(screening, "prepare_ligand_from_smiles", fake_ligand)
    monkeypatch.setattr(screening, "fetch_drug_smiles", lambda names, cache_path, **kwargs: {
        "drug_a": "CCO",
        "drug_b": "CCN",
        "drug_c": "CCC",
    })
    monkeypatch.setattr(screening, "ensure_vina", lambda bin_dir, url, force=False: Path(bin_dir) / "vina.exe")
    monkeypatch.setattr(screening, "run_vina", fake_vina)

    settings = {
        "paths": {
            "external_dir": tmp_path / "ext",
            "models_dir": tmp_path / "models",
            "results_dir": tmp_path / "results",
            "bins_dir": tmp_path / "bin",
        },
        "screening": {
            "target_uniprot": "P00533",
            "target_name": "EGFR",
            "pocket_residues": [790, 793],
            "box_size": [22.0, 22.0, 22.0],
            "exhaustiveness": 8,
            "cpu": 2,
            "timeout_seconds": 30,
            "obabel_exe": sys.executable,
            "drugs": ["drug_a", "drug_b", "drug_c"],
        },
    }
    summary = screening.run_screening(settings)
    assert summary["n_drugs_requested"] == 3
    assert summary["n_drugs_docked"] == 2
    assert len(summary["failed"]) == 1 and summary["failed"][0]["drug"] == "drug_b"
    assert summary["box_center"] == [3.0, 5.0, 8.0]
    frame = pd.read_csv(summary["results_csv"])
    assert frame["drug_name"].tolist() == ["drug_a", "drug_c"]
    assert frame["rank"].tolist() == [1, 2]
    meta = json.loads(Path(summary["meta_json"]).read_text(encoding="utf-8"))
    assert meta["receptor"]["model_entity_id"] == "AF-TEST-F1"
    assert meta["n_drugs_docked"] == 2

    limited = screening.run_screening(settings, limit=1)
    assert limited["n_drugs_requested"] == 1 and limited["n_drugs_docked"] == 1
