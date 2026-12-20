"""Parse one mmCIF file into residue rows.

Biotite reads the file first; Biopython is the fallback when Biotite cannot
read it. The parser never raises for a bad file: it returns a ``ParseResult``
with an error text instead, so one broken file cannot stop a Spark job.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from .schema import empty_frame

# Standard amino acids, kept here so the parser works without Biotite (the
# API image installs Biopython only).
_STANDARD_ONE_LETTER = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}

# Residue names that Biotite's one-letter lookup does not resolve.
_EXTRA_ONE_LETTER = {
    "MSE": "M",
    "FME": "M",
    "SEP": "S",
    "TPO": "T",
    "PTR": "Y",
    "CSO": "C",
    "CSD": "C",
    "CME": "C",
    "OCS": "C",
    "CAS": "C",
    "KCX": "K",
    "LLP": "K",
    "MLY": "K",
    "M3L": "K",
    "PCA": "E",
    "HYP": "P",
    "SEC": "U",
    "PYL": "O",
}

_MISSING = {"", ".", "?"}


class ParseError(Exception):
    """Raised inside the parser when a file has no usable structure."""


@dataclass
class ParseResult:
    frame: pd.DataFrame
    error: str | None = None
    meta: dict = field(default_factory=dict)


def is_amino_acid(residue_name: str) -> bool:
    """True for a standard or modified amino acid, false for ligands and water."""

    name = (residue_name or "").strip().upper()
    if not name:
        return False
    if len(name) != 3:
        # mmCIF names nucleotides with one letter (A, C, G, U), amino acids
        # with three letters.
        return False
    if name in _STANDARD_ONE_LETTER or name in _EXTRA_ONE_LETTER:
        return True
    try:
        from biotite.structure.info import one_letter_code

        return bool(one_letter_code(name))
    except Exception:
        return False


def one_letter(residue_name: str) -> str:
    """Return the 1-letter code for a 3-letter residue name."""

    name = (residue_name or "").strip().upper()
    if not name:
        return "X"
    if name in _STANDARD_ONE_LETTER:
        return _STANDARD_ONE_LETTER[name]
    if name in _EXTRA_ONE_LETTER:
        return _EXTRA_ONE_LETTER[name]
    try:
        from biotite.structure.info import one_letter_code

        code = one_letter_code(name)
    except Exception:
        code = None
    if code and len(code) == 1 and code.isalpha():
        return code.upper()
    return "X"


def parse_cif(
    path: str | Path,
    uniprot_id: str,
    source: str,
    source_id: str,
    protein_length: int | None = None,
) -> ParseResult:
    """Parse one mmCIF file and return residue rows or an error."""

    try:
        arrays = _load_atom_site(Path(path))
        frame, meta = _residue_frame(arrays, uniprot_id, source, source_id)
    except ParseError as exc:
        return ParseResult(empty_frame(), str(exc), {})
    except Exception as exc:  # noqa: BLE001 - every file error is data, not a crash
        return ParseResult(empty_frame(), f"{type(exc).__name__}: {exc}", {})

    return _finish_result(frame, meta, protein_length)


def parse_pdb(
    path: str | Path,
    uniprot_id: str,
    source: str,
    source_id: str,
    protein_length: int | None = None,
) -> ParseResult:
    """Parse one PDB file and return residue rows or an error (PPD-20 upload)."""

    try:
        arrays = _load_pdb_with_biopython(Path(path))
        frame, meta = _residue_frame(arrays, uniprot_id, source, source_id)
    except ParseError as exc:
        return ParseResult(empty_frame(), str(exc), {})
    except Exception as exc:  # noqa: BLE001 - every file error is data, not a crash
        return ParseResult(empty_frame(), f"{type(exc).__name__}: {exc}", {})
    return _finish_result(frame, meta, protein_length)


def _finish_result(
    frame: pd.DataFrame, meta: dict, protein_length: int | None
) -> ParseResult:
    if frame.empty:
        return ParseResult(empty_frame(), "no residues in selected chain", meta)
    if protein_length:
        meta["sequence_mismatch"] = len(frame) != int(protein_length)
        frame["sequence_mismatch"] = meta["sequence_mismatch"]
    else:
        meta["sequence_mismatch"] = None
        frame["sequence_mismatch"] = False
    return ParseResult(frame, None, meta)


def _load_pdb_with_biopython(path: Path) -> dict[str, np.ndarray | None]:
    from Bio.PDB import PDBParser

    try:
        structure = PDBParser(QUIET=True).get_structure("upload", str(path))
    except Exception as exc:  # noqa: BLE001 - parser errors are file data
        raise ParseError(f"cannot read PDB: {exc}") from exc
    models = list(structure)
    if not models:
        raise ParseError("empty PDB file")

    columns: dict[str, list] = {
        name: []
        for name in (
            "group",
            "atom_name",
            "comp_id",
            "chain_id",
            "seq_id",
            "ins_code",
            "altloc",
            "occupancy",
            "b_factor",
            "x",
            "y",
            "z",
        )
    }
    for chain in models[0]:
        chain_id = str(chain.id).strip() or "A"
        for residue in chain:
            hetflag, seq_id, ins_code = residue.get_id()
            group = "ATOM" if str(hetflag).strip() == "" else "HETATM"
            comp_id = str(residue.get_resname()).strip()
            for atom in residue.get_atoms():
                x, y, z = atom.get_coord()
                columns["group"].append(group)
                columns["atom_name"].append(str(atom.get_name()).strip())
                columns["comp_id"].append(comp_id)
                columns["chain_id"].append(chain_id)
                columns["seq_id"].append(str(seq_id))
                columns["ins_code"].append(str(ins_code).strip() or "?")
                columns["altloc"].append(str(atom.get_altloc()).strip() or "?")
                columns["occupancy"].append(atom.get_occupancy())
                columns["b_factor"].append(atom.get_bfactor())
                columns["x"].append(float(x))
                columns["y"].append(float(y))
                columns["z"].append(float(z))
    if not columns["atom_name"]:
        raise ParseError("no atoms in PDB file")
    arrays: dict[str, np.ndarray | None] = {
        "model": None,
        "group": np.asarray(columns["group"], dtype=str),
        "atom_name": np.asarray(columns["atom_name"], dtype=str),
        "comp_id": np.asarray(columns["comp_id"], dtype=str),
        "chain_id": np.asarray(columns["chain_id"], dtype=str),
        "seq_id": np.asarray(columns["seq_id"], dtype=str),
        "ins_code": np.asarray(columns["ins_code"], dtype=str),
        "altloc": np.asarray(columns["altloc"], dtype=str),
        "occupancy": np.asarray(columns["occupancy"], dtype=float),
        "b_factor": np.asarray(columns["b_factor"], dtype=float),
        "x": np.asarray(columns["x"], dtype=float),
        "y": np.asarray(columns["y"], dtype=float),
        "z": np.asarray(columns["z"], dtype=float),
    }
    return arrays


# --------------------------------------------------------------------------- #
# mmCIF reading
# --------------------------------------------------------------------------- #


def _load_atom_site(path: Path) -> dict[str, np.ndarray]:
    try:
        return _load_with_biotite(path)
    except Exception:
        return _load_with_biopython(path)


def _load_with_biotite(path: Path) -> dict[str, np.ndarray]:
    from biotite.structure.io.pdbx import CIFFile

    cif = CIFFile.read(str(path))
    keys = list(cif.keys())
    if not keys:
        raise ParseError("empty mmCIF file (no data block)")
    block = cif[keys[0]]
    try:
        category = block["atom_site"]
    except Exception as exc:  # noqa: BLE001 - biotite raises different errors per version
        raise ParseError("no _atom_site category") from exc

    def column(*names: str) -> np.ndarray | None:
        for name in names:
            if name in category:
                values = category[name].as_array()
                if values.size:
                    return values.astype(str)
        return None

    return _normalize(
        group=column("group_PDB"),
        model=column("pdbx_PDB_model_num"),
        atom_name=column("label_atom_id", "auth_atom_id"),
        comp_id=column("auth_comp_id", "label_comp_id"),
        chain_id=column("auth_asym_id", "label_asym_id"),
        seq_id=column("auth_seq_id", "label_seq_id"),
        ins_code=column("pdbx_PDB_ins_code"),
        altloc=column("label_alt_id"),
        occupancy=column("occupancy"),
        b_factor=column("B_iso_or_equiv"),
        x=column("Cartn_x"),
        y=column("Cartn_y"),
        z=column("Cartn_z"),
    )


def _load_with_biopython(path: Path) -> dict[str, np.ndarray]:
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    try:
        raw = MMCIF2Dict(str(path))
    except Exception as exc:  # noqa: BLE001
        raise ParseError(f"cannot read mmCIF: {exc}") from exc
    if not raw:
        raise ParseError("empty mmCIF file (no data block)")

    def column(*names: str) -> np.ndarray | None:
        for name in names:
            values = raw.get(f"_atom_site.{name}")
            if values:
                return np.asarray(values, dtype=str)
        return None

    return _normalize(
        group=column("group_PDB"),
        model=column("pdbx_PDB_model_num"),
        atom_name=column("label_atom_id", "auth_atom_id"),
        comp_id=column("auth_comp_id", "label_comp_id"),
        chain_id=column("auth_asym_id", "label_asym_id"),
        seq_id=column("auth_seq_id", "label_seq_id"),
        ins_code=column("pdbx_PDB_ins_code"),
        altloc=column("label_alt_id"),
        occupancy=column("occupancy"),
        b_factor=column("B_iso_or_equiv"),
        x=column("Cartn_x"),
        y=column("Cartn_y"),
        z=column("Cartn_z"),
    )


def _normalize(**columns: np.ndarray | None) -> dict[str, np.ndarray]:
    if columns["atom_name"] is None or columns["comp_id"] is None:
        raise ParseError("_atom_site has no atom or residue name column")
    if columns["chain_id"] is None or columns["seq_id"] is None:
        raise ParseError("_atom_site has no chain or sequence id column")
    if columns["x"] is None or columns["y"] is None or columns["z"] is None:
        raise ParseError("_atom_site has no coordinate columns")

    size = len(columns["atom_name"])
    if size == 0:
        raise ParseError("_atom_site loop has no rows")
    if columns["comp_id"] is not None and len(columns["comp_id"]) != size:
        raise ParseError("_atom_site columns have different lengths")

    out: dict[str, np.ndarray] = {}
    for name, values in columns.items():
        if values is None:
            out[name] = None
        elif len(values) != size:
            out[name] = None
        else:
            out[name] = values
    return out


# --------------------------------------------------------------------------- #
# Residue table
# --------------------------------------------------------------------------- #


def _residue_frame(
    arrays: dict[str, np.ndarray | None],
    uniprot_id: str,
    source: str,
    source_id: str,
) -> tuple[pd.DataFrame, dict]:
    # Keep ATOM records and HETATM records that are amino acids (for example
    # MSE). Water, ions and ligands are not part of the residue chain.
    comp_ids = arrays["comp_id"]
    keep = np.array([is_amino_acid(name) for name in comp_ids], dtype=bool)
    if arrays.get("group") is not None:
        keep &= np.isin(arrays["group"], ["ATOM", "HETATM"])
    if not keep.any():
        raise ParseError("no amino acid rows in _atom_site")
    arrays = {
        key: (values[keep] if values is not None else None)
        for key, values in arrays.items()
    }

    if arrays.get("model") is not None:
        models = arrays["model"]
        first_model = models[0]
        keep = models == first_model
        types = set(models[keep])
        if len(types) == 1:
            arrays = {
                key: (values[keep] if values is not None else None)
                for key, values in arrays.items()
            }

    chains = arrays["chain_id"]
    seq_ids = arrays["seq_id"]
    ins_codes = arrays["ins_code"]
    if ins_codes is None:
        ins_codes = np.array([""] * len(arrays["atom_name"]))

    comp_ids = arrays["comp_id"]
    chain_keys: dict[str, dict[tuple[str, str, str], None]] = {}
    for chain, seq, ins, comp in zip(chains, seq_ids, ins_codes, comp_ids):
        chain_keys.setdefault(chain, {})[(seq, ins, comp)] = None
    ca_counts: dict[str, int] = {name: 0 for name in chain_keys}
    for chain, atom_name in zip(chains, arrays["atom_name"]):
        if atom_name == "CA":
            ca_counts[chain] += 1
    # A chain can be the longest yet hold no Cα atom (for example RNA in a
    # protein-RNA complex), so prefer chains that have Cα atoms.
    chain_id = max(
        chain_keys,
        key=lambda name: (ca_counts[name] > 0, len(chain_keys[name])),
    )
    n_chains = len(chain_keys)

    residue_rows: dict[tuple[str, str], dict] = {}
    for index in range(len(arrays["atom_name"])):
        if chains[index] != chain_id:
            continue
        key = (seq_ids[index], ins_codes[index], arrays["comp_id"][index])
        residue = residue_rows.setdefault(
            key,
            {
                "name": arrays["comp_id"][index],
                "atoms": {},
            },
        )
        atom_name = arrays["atom_name"][index]
        altloc = arrays["altloc"][index] if arrays["altloc"] is not None else ""
        occupancy = _to_float(
            arrays["occupancy"][index] if arrays["occupancy"] is not None else None,
            default=1.0,
        )
        score = (0 if altloc in _MISSING else 1, occupancy or 0.0)
        previous = residue["atoms"].get(atom_name)
        if previous is None or score >= previous["score"]:
            residue["atoms"][atom_name] = {
                "score": score,
                "x": _to_float(arrays["x"][index]),
                "y": _to_float(arrays["y"][index]),
                "z": _to_float(arrays["z"][index]),
                "b_factor": _to_float(
                    arrays["b_factor"][index]
                    if arrays["b_factor"] is not None
                    else None
                ),
            }

    rows = []
    for residue_index, (_key, residue) in enumerate(residue_rows.items(), start=1):
        ca = residue["atoms"].get("CA")
        b_factor = ca["b_factor"] if ca else None
        rows.append(
            {
                "uniprot_id": uniprot_id,
                "source": source,
                "source_id": source_id,
                "chain_id": chain_id,
                "residue_index": residue_index,
                "residue_name": residue["name"],
                "residue_one_letter": one_letter(residue["name"]),
                "ca_x": ca["x"] if ca else None,
                "ca_y": ca["y"] if ca else None,
                "ca_z": ca["z"] if ca else None,
                "b_factor": b_factor,
                "plddt": b_factor if source == "alphafold" else None,
                "is_missing_ca": ca is None,
            }
        )

    meta = {
        "chain_id": chain_id,
        "n_chains": n_chains,
        "n_residues": len(rows),
        "selected_chain_residues": len(chain_keys[chain_id]),
    }
    return pd.DataFrame(rows), meta


def _to_float(value: object, default: float | None = None) -> float | None:
    if value is None:
        return default
    text = str(value).strip()
    if text in _MISSING:
        return default
    try:
        number = float(text)
    except ValueError:
        return default
    if number != number:  # NaN
        return default
    return number
