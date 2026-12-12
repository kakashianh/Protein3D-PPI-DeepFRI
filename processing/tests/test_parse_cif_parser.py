from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from parse_cif import parser as parser_module
from parse_cif.parser import one_letter, parse_cif
from parse_cif.schema import RESIDUE_COLUMNS, cast_frame, spark_schema

COLUMNS = [
    "group_PDB",
    "id",
    "type_symbol",
    "label_atom_id",
    "label_alt_id",
    "label_comp_id",
    "label_asym_id",
    "label_seq_id",
    "pdbx_PDB_ins_code",
    "Cartn_x",
    "Cartn_y",
    "Cartn_z",
    "occupancy",
    "B_iso_or_equiv",
    "auth_seq_id",
    "auth_comp_id",
    "auth_asym_id",
    "auth_atom_id",
    "pdbx_PDB_model_num",
]


def atom(
    chain: str,
    seq: int,
    res: str,
    name: str = "CA",
    x: float = 1.0,
    y: float = 2.0,
    z: float = 3.0,
    b: float = 10.0,
    altloc: str = ".",
    occupancy: float = 1.0,
    model: int = 1,
    group: str = "ATOM",
) -> dict:
    return {
        "group_PDB": group,
        "id": 1,
        "type_symbol": "C",
        "label_atom_id": name,
        "label_alt_id": altloc,
        "label_comp_id": res,
        "label_asym_id": chain,
        "label_seq_id": seq,
        "pdbx_PDB_ins_code": "?",
        "Cartn_x": x,
        "Cartn_y": y,
        "Cartn_z": z,
        "occupancy": occupancy,
        "B_iso_or_equiv": b,
        "auth_seq_id": seq,
        "auth_comp_id": res,
        "auth_asym_id": chain,
        "auth_atom_id": name,
        "pdbx_PDB_model_num": model,
    }


def write_cif(path: Path, atoms: list[dict], include_atom_site: bool = True) -> Path:
    lines = ["data_TEST", "#"]
    if include_atom_site:
        lines.append("loop_")
        lines.extend(f"_atom_site.{column}" for column in COLUMNS)
        for entry in atoms:
            lines.append(" ".join(str(entry[column]) for column in COLUMNS))
    lines.append("#")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def single_chain(tmp_path: Path) -> Path:
    atoms = [
        atom("A", 1, "MET", x=1.0),
        atom("A", 1, "MET", name="N", x=0.0),
        atom("A", 2, "ALA", y=4.0),
        atom("A", 3, "LYS", z=6.0, b=25.5),
    ]
    return write_cif(tmp_path / "pdb_1ABC.cif", atoms)


def test_single_chain_rows(single_chain: Path) -> None:
    result = parse_cif(single_chain, "P00001", "pdb", "1ABC")
    assert result.error is None
    frame = result.frame
    assert list(frame.columns) == list(RESIDUE_COLUMNS)
    assert frame["residue_index"].tolist() == [1, 2, 3]
    assert frame["residue_one_letter"].tolist() == ["M", "A", "K"]
    assert frame["chain_id"].unique().tolist() == ["A"]
    assert frame["ca_x"].tolist()[0] == pytest.approx(1.0)
    assert frame["b_factor"].tolist()[2] == pytest.approx(25.5)
    assert frame["plddt"].isna().all()
    assert not frame["is_missing_ca"].any()
    assert result.meta["n_chains"] == 1


def test_picks_chain_with_most_residues(tmp_path: Path) -> None:
    atoms = [atom("A", 1, "ALA"), atom("B", 1, "GLY"), atom("B", 2, "SER"), atom("B", 3, "THR")]
    path = write_cif(tmp_path / "pdb_2DEF.cif", atoms)
    result = parse_cif(path, "P00002", "pdb", "2DEF")
    assert result.error is None
    assert result.frame["chain_id"].unique().tolist() == ["B"]
    assert len(result.frame) == 3
    assert result.meta["n_chains"] == 2


def test_ignores_nucleotide_chains(tmp_path: Path) -> None:
    atoms = [atom("R", seq, "C", name="C1'") for seq in range(1, 6)]
    atoms += [atom("A", 1, "MET"), atom("A", 2, "ALA")]
    path = write_cif(tmp_path / "pdb_4GHI.cif", atoms)
    result = parse_cif(path, "P00004", "pdb", "4GHI")
    assert result.error is None
    assert result.frame["chain_id"].unique().tolist() == ["A"]
    assert len(result.frame) == 2


def test_prefers_chain_with_ca_atoms(tmp_path: Path) -> None:
    atoms = [atom("A", 1, "MET"), atom("A", 2, "ALA")]
    atoms += [atom("B", seq, "GLY", name="CB") for seq in range(1, 6)]
    path = write_cif(tmp_path / "pdb_5JKL.cif", atoms)
    result = parse_cif(path, "P00005", "pdb", "5JKL")
    assert result.error is None
    assert result.frame["chain_id"].unique().tolist() == ["A"]
    assert not result.frame["is_missing_ca"].any()


def test_alphafold_plddt_comes_from_b_factor(tmp_path: Path) -> None:
    path = write_cif(tmp_path / "AF-P00003.cif", [atom("A", 1, "MSE", b=87.5)])
    result = parse_cif(path, "P00003", "alphafold", "AF-P00003-F1")
    assert result.error is None
    row = result.frame.iloc[0]
    assert row["plddt"] == pytest.approx(87.5)
    assert row["b_factor"] == pytest.approx(87.5)
    assert row["residue_one_letter"] == "M"


def test_altloc_keeps_highest_occupancy(tmp_path: Path) -> None:
    atoms = [
        atom("A", 1, "SER", altloc="A", occupancy=0.4, x=9.0),
        atom("A", 1, "SER", altloc="B", occupancy=0.6, x=5.0),
    ]
    path = write_cif(tmp_path / "pdb_3GHI.cif", atoms)
    result = parse_cif(path, "P00004", "pdb", "3GHI")
    assert result.error is None
    assert result.frame["ca_x"].tolist() == [pytest.approx(5.0)]


def test_missing_ca_is_flagged(tmp_path: Path) -> None:
    atoms = [atom("A", 1, "ALA"), atom("A", 2, "GLY", name="N")]
    path = write_cif(tmp_path / "pdb_4JKL.cif", atoms)
    result = parse_cif(path, "P00005", "pdb", "4JKL")
    assert result.error is None
    missing = result.frame[result.frame["is_missing_ca"]]
    assert len(missing) == 1
    assert pd.isna(missing.iloc[0]["ca_x"])


def test_first_model_only(tmp_path: Path) -> None:
    atoms = [atom("A", 1, "ALA", model=1), atom("A", 1, "ALA", model=2, x=50.0)]
    path = write_cif(tmp_path / "pdb_5MNO.cif", atoms)
    result = parse_cif(path, "P00006", "pdb", "5MNO")
    assert result.error is None
    assert len(result.frame) == 1
    assert result.frame.iloc[0]["ca_x"] == pytest.approx(1.0)


def test_sequence_mismatch_flag(single_chain: Path) -> None:
    result = parse_cif(single_chain, "P00001", "pdb", "1ABC", protein_length=10)
    assert result.frame["sequence_mismatch"].all()


def test_empty_file_returns_error(tmp_path: Path) -> None:
    path = tmp_path / "empty.cif"
    path.write_text("", encoding="utf-8")
    result = parse_cif(path, "P00007", "pdb", "EMPTY")
    assert result.error
    assert result.frame.empty


def test_file_without_atom_site_returns_error(tmp_path: Path) -> None:
    path = write_cif(tmp_path / "noatom.cif", [], include_atom_site=False)
    result = parse_cif(path, "P00008", "pdb", "NOATOM")
    assert result.error
    assert "_atom_site" in result.error


def test_biopython_fallback(single_chain: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    def boom(_path: Path):
        raise RuntimeError("biotite failed")

    monkeypatch.setattr(parser_module, "_load_with_biotite", boom)
    result = parse_cif(single_chain, "P00001", "pdb", "1ABC")
    assert result.error is None
    assert result.frame["residue_one_letter"].tolist() == ["M", "A", "K"]


def test_water_and_ligands_are_ignored(tmp_path: Path) -> None:
    atoms = [
        atom("A", 1, "ALA"),
        atom("A", 2, "HOH", name="O", group="HETATM"),
        atom("A", 2, "SO4", name="S", group="HETATM"),
        atom("A", 3, "GLY"),
    ]
    path = write_cif(tmp_path / "pdb_6PQR.cif", atoms)
    result = parse_cif(path, "P00009", "pdb", "6PQR")
    assert result.error is None
    assert result.frame["residue_name"].tolist() == ["ALA", "GLY"]
    assert result.frame["residue_index"].tolist() == [1, 2]


def test_hetatm_modified_residue_is_kept(tmp_path: Path) -> None:
    path = write_cif(
        tmp_path / "pdb_7STU.cif",
        [atom("A", 1, "MSE", group="HETATM"), atom("A", 2, "ALA")],
    )
    result = parse_cif(path, "P00010", "pdb", "7STU")
    assert result.error is None
    assert result.frame["residue_one_letter"].tolist() == ["M", "A"]


def test_one_letter_mapping() -> None:
    assert one_letter("MSE") == "M"
    assert one_letter("ALA") == "A"
    assert one_letter("ZZZ") == "X"


def test_cast_frame_orders_and_fills_columns() -> None:
    frame = cast_frame(pd.DataFrame({"uniprot_id": ["P1"], "residue_index": [1]}))
    assert list(frame.columns) == list(RESIDUE_COLUMNS)
    assert frame["is_missing_ca"].tolist() == [False]


def test_spark_schema_matches_columns() -> None:
    assert [field.name for field in spark_schema().fields] == list(RESIDUE_COLUMNS)


def test_real_pdb_file_if_present() -> None:
    path = Path(__file__).resolve().parents[2] / "ingestion" / "data" / "raw" / "P00533" / "pdb_8A27.cif"
    if not path.is_file():
        pytest.skip("no downloaded mmCIF file")
    result = parse_cif(path, "P00533", "pdb", "8A27")
    assert result.error is None
    assert len(result.frame) > 100
    assert np.isfinite(result.frame["ca_x"].dropna()).all()
