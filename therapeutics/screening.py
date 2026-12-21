"""Structure-based drug screening: AlphaFold receptor, ligand preparation, Vina docking."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd
import requests

from .common import REPO_ROOT, download_file, ensure_dir, write_json

ALPHAFOLD_API = "https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
PUBCHEM_URL = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}"
    "/property/CanonicalSMILES/JSON"
)


class ScreeningError(RuntimeError):
    """Raised when a screening step cannot produce a docking result."""


class DockingError(ScreeningError):
    """Raised when Vina fails for one ligand."""


def _slug(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(name).lower()).strip("_") or "ligand"


def _display_path(path: Path) -> str:
    """Repository-relative POSIX path when possible, else the absolute path."""

    path = Path(path)
    try:
        return path.resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return str(path)


def fetch_alphafold_structure(uniprot_id: str, dest_dir: Path, force: bool = False, session=None) -> dict:
    """Download the AlphaFold monomer structure (PDB, or CIF fallback) and keep metadata."""

    dest_dir = ensure_dir(dest_dir)
    meta_path = dest_dir / f"{uniprot_id}_meta.json"
    if meta_path.is_file() and not force:
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            meta = {}
        if isinstance(meta, dict):
            cached_name = Path(str(meta.get("path") or "")).name or str(meta.get("file") or "")
            cached = dest_dir / cached_name if cached_name else None
            if cached is not None and cached.is_file() and cached.stat().st_size > 0:
                meta["path"] = str(cached)
                meta.setdefault("uniprot_id", uniprot_id)
                return meta
    client = session or requests
    response = client.get(ALPHAFOLD_API.format(uniprot_id=uniprot_id), timeout=60)
    response.raise_for_status()
    records = response.json()
    if not isinstance(records, list) or not records:
        raise ScreeningError(f"AlphaFold API returned no record for {uniprot_id}")
    record = records[0]
    url = record.get("pdbUrl")
    suffix = ".pdb"
    if not url:
        url = record.get("cifUrl")
        suffix = ".cif"
    if not url:
        raise ScreeningError(f"AlphaFold record for {uniprot_id} has no pdbUrl/cifUrl")
    dest = dest_dir / f"{uniprot_id}{suffix}"
    download_file(url, dest, timeout=120, force=force)
    meta = {
        "uniprot_id": uniprot_id,
        "model_entity_id": record.get("modelEntityId"),
        "latest_version": record.get("latestVersion"),
        "global_plddt": record.get("globalMetricValue"),
        "url": url,
        "format": suffix.lstrip("."),
        "path": str(dest),
    }
    write_json(meta_path, meta)
    return meta


def ensure_pdb_structure(path: Path, obabel_exe: str, force: bool = False, timeout: int = 180) -> Path:
    """Return a PDB file; convert a CIF fallback to PDB with Open Babel."""

    path = Path(path)
    if path.suffix.lower() == ".pdb":
        return path
    pdb_path = path.with_suffix(".pdb")
    if pdb_path.is_file() and pdb_path.stat().st_size > 0 and not force:
        return pdb_path
    fmt = path.suffix.lstrip(".").lower() or "cif"
    command = [str(obabel_exe), f"-i{fmt}", str(path), "-opdb", "-O", str(pdb_path)]
    _run_obabel(command, timeout, path.name)
    if not pdb_path.is_file() or pdb_path.stat().st_size == 0:
        raise ScreeningError(f"obabel produced no PDB from {path}")
    if not any(
        line.startswith("ATOM")
        for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    ):
        raise ScreeningError(f"converted PDB has no ATOM records: {pdb_path}")
    return pdb_path


def pocket_center(pdb_path: Path, residue_start: int, residue_end: int) -> tuple[float, float, float]:
    """Mean heavy-atom position of a residue range, used as the docking box center."""

    if int(residue_end) < int(residue_start):
        raise ValueError(f"residue_end {residue_end} < residue_start {residue_start}")
    coords = []
    for line in Path(pdb_path).read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM"):
            continue
        try:
            res_seq = int(line[22:26])
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            continue
        if not (int(residue_start) <= res_seq <= int(residue_end)):
            continue
        atom_name = line[12:16].strip()
        element = line[76:78].strip() if len(line) >= 78 else ""
        if element == "H" or atom_name.startswith("H"):
            continue
        coords.append((x, y, z))
    if not coords:
        raise ValueError(f"no heavy atoms in residues {residue_start}-{residue_end} of {pdb_path}")
    center = np.asarray(coords, dtype=float).mean(axis=0)
    return tuple(round(float(value), 3) for value in center)


def ensure_vina(bin_dir: Path, download_url: str, force: bool = False) -> Path:
    """Return the Vina executable, downloading the release binary when missing."""

    name = "vina.exe" if os.name == "nt" else "vina"
    path = Path(bin_dir) / name
    if path.is_file() and path.stat().st_size > 0 and not force:
        return path
    if not download_url:
        raise ScreeningError("Vina binary is missing and no download URL is configured")
    download_file(download_url, path, timeout=120, force=force)
    if os.name != "nt":
        os.chmod(path, 0o755)
    return path


def _run_obabel(command: list[str], timeout: int, label: str) -> None:
    try:
        result = subprocess.run(command, capture_output=True, text=True, timeout=timeout)
    except FileNotFoundError as exc:
        raise ScreeningError(f"obabel not found: {exc}") from exc
    except subprocess.TimeoutExpired as exc:
        raise ScreeningError(f"obabel timed out on {label} after {timeout}s") from exc
    if result.returncode != 0:
        message = (result.stderr or result.stdout or "").strip()[-400:]
        raise ScreeningError(f"obabel failed on {label}: {message}")


def find_obabel(configured: str | None = None) -> str | None:
    """Locate the Open Babel CLI: config value, PATH, then the current venv."""

    candidates = []
    if configured:
        candidates.append(Path(configured))
    which = shutil.which("obabel")
    if which:
        candidates.append(Path(which))
    name = "obabel.exe" if os.name == "nt" else "obabel"
    candidates.append(Path(sys.executable).with_name(name))
    for candidate in candidates:
        if candidate.is_file():
            return str(candidate.resolve())
    return None


def _count_pdbqt_atoms(path: Path) -> tuple[int, int]:
    """Count heavy atoms and hydrogen atoms in a PDBQT file."""

    atoms = 0
    hydrogens = 0
    for line in Path(path).read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        atoms += 1
        atom_type = line.split()[-1] if line.split() else ""
        if atom_type.startswith("H"):
            hydrogens += 1
    return atoms, hydrogens


def prepare_receptor(
    pdb_path: Path, pdbqt_path: Path, obabel_exe: str, force: bool = False, timeout: int = 180
) -> dict:
    """Convert an AlphaFold PDB into a rigid receptor PDBQT with Open Babel."""

    pdb_path = Path(pdb_path)
    pdbqt_path = Path(pdbqt_path)
    ensure_dir(pdbqt_path.parent)
    if pdbqt_path.is_file() and pdbqt_path.stat().st_size > 0 and not force:
        atoms, hydrogens = _count_pdbqt_atoms(pdbqt_path)
        if atoms > 0 and hydrogens > 0:
            return {"path": str(pdbqt_path), "atoms": atoms, "hydrogens": hydrogens, "prepared": False}
    if not pdb_path.is_file():
        raise ScreeningError(f"receptor structure not found: {pdb_path}")
    command = [
        str(obabel_exe),
        "-ipdb",
        str(pdb_path),
        "-opdbqt",
        "-O",
        str(pdbqt_path),
        "-xr",
        "-p",
        "7.4",
    ]
    _run_obabel(command, timeout, pdb_path.name)
    if not pdbqt_path.is_file() or pdbqt_path.stat().st_size == 0:
        raise ScreeningError(f"obabel produced no receptor PDBQT for {pdb_path}")
    atoms, hydrogens = _count_pdbqt_atoms(pdbqt_path)
    if atoms == 0:
        raise ScreeningError(f"receptor PDBQT has no ATOM records: {pdbqt_path}")
    if hydrogens == 0:
        raise ScreeningError(f"receptor PDBQT has no polar hydrogens: {pdbqt_path}")
    return {"path": str(pdbqt_path), "atoms": atoms, "hydrogens": hydrogens, "prepared": True}


def prepare_ligand_from_smiles(
    smiles: str, pdbqt_path: Path, obabel_exe: str, force: bool = False, timeout: int = 180
) -> dict:
    """Generate a 3D ligand pose with RDKit and convert it to PDBQT with Open Babel."""

    from rdkit import Chem
    from rdkit.Chem import AllChem

    pdbqt_path = Path(pdbqt_path)
    ensure_dir(pdbqt_path.parent)
    if pdbqt_path.is_file() and pdbqt_path.stat().st_size > 0 and not force:
        return {"path": str(pdbqt_path), "prepared": False}
    if not isinstance(smiles, str) or not smiles.strip():
        raise ScreeningError("ligand SMILES is empty")
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ScreeningError(f"invalid SMILES for ligand preparation: {smiles!r}")
    molecule = Chem.AddHs(molecule)
    embed = AllChem.ETKDGv3()
    embed.randomSeed = 42
    if AllChem.EmbedMolecule(molecule, embed) != 0:
        embed.useRandomCoords = True
        if AllChem.EmbedMolecule(molecule, embed) != 0:
            raise ScreeningError(f"RDKit could not embed 3D coordinates for {smiles!r}")
    try:
        AllChem.MMFFOptimizeMolecule(molecule)
    except Exception:
        pass
    intermediate = pdbqt_path.with_suffix(".pdb")
    intermediate.write_text(Chem.MolToPDBBlock(molecule), encoding="utf-8")
    command = [
        str(obabel_exe),
        "-ipdb",
        str(intermediate),
        "-opdbqt",
        "--partialcharge",
        "gasteiger",
        "-O",
        str(pdbqt_path),
    ]
    try:
        _run_obabel(command, timeout, pdbqt_path.name)
    finally:
        if intermediate.exists():
            intermediate.unlink()
    if not pdbqt_path.is_file() or pdbqt_path.stat().st_size == 0:
        raise ScreeningError(f"obabel produced no ligand PDBQT for {smiles!r}")
    text = pdbqt_path.read_text(encoding="utf-8", errors="ignore")
    if "ROOT" not in text and "ATOM" not in text:
        raise ScreeningError(f"ligand PDBQT has no atoms: {pdbqt_path}")
    return {"path": str(pdbqt_path), "prepared": True}


def fetch_drug_smiles(
    names: list[str], cache_path: Path, force: bool = False, session=None, pause: float = 0.2
) -> dict:
    """Resolve drug names to canonical SMILES through PubChem, with a local JSON cache."""

    cache_path = Path(cache_path)
    cached = {}
    if cache_path.is_file():
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            cached = {}
    client = session or requests
    result = {}
    changed = False
    for name in names:
        if not force and name in cached:
            result[name] = cached[name]
            continue
        response = client.get(PUBCHEM_URL.format(name=quote(str(name))), timeout=60)
        if response.status_code != 200:
            raise ScreeningError(f"PubChem has no SMILES for {name!r} (HTTP {response.status_code})")
        payload = response.json()
        properties = payload.get("PropertyTable", {}).get("Properties") or []
        if not properties:
            raise ScreeningError(f"PubChem returned no properties for {name!r}")
        smiles = properties[0].get("ConnectivitySMILES") or properties[0].get("CanonicalSMILES")
        if not smiles:
            raise ScreeningError(f"PubChem returned no SMILES for {name!r}")
        cached[name] = smiles
        result[name] = smiles
        changed = True
        if pause:
            time.sleep(pause)
    if changed:
        write_json(cache_path, cached)
    return result


def parse_vina_affinity(text: str) -> float:
    """Best affinity (kcal/mol) from a Vina output PDBQT or stdout table."""

    match = re.search(r"REMARK\s+VINA\s+RESULT:\s*(-?\d+(?:\.\d+)?)", text)
    if match:
        return float(match.group(1))
    match = re.search(r"^\s*1\s+(-?\d+\.\d+)\s+", text, flags=re.MULTILINE)
    if match:
        return float(match.group(1))
    raise ValueError("no Vina affinity found in output")


def run_vina(
    vina_exe: Path,
    receptor_pdbqt: Path,
    ligand_pdbqt: Path,
    out_pdbqt: Path,
    center: tuple[float, float, float],
    box_size: tuple[float, float, float],
    exhaustiveness: int = 8,
    cpu: int = 4,
    seed: int = 42,
    timeout: int = 300,
) -> dict:
    """Dock one ligand with AutoDock Vina and return the best affinity."""

    if len(center) != 3 or len(box_size) != 3:
        raise ValueError("center and box_size must have 3 values")
    if any(float(value) <= 0 for value in box_size):
        raise ValueError(f"box_size values must be positive, got {box_size}")
    out_pdbqt = Path(out_pdbqt)
    ensure_dir(out_pdbqt.parent)
    command = [
        str(vina_exe),
        "--receptor", str(receptor_pdbqt),
        "--ligand", str(ligand_pdbqt),
        "--out", str(out_pdbqt),
        "--center_x", f"{float(center[0]):.3f}",
        "--center_y", f"{float(center[1]):.3f}",
        "--center_z", f"{float(center[2]):.3f}",
        "--size_x", f"{float(box_size[0]):.3f}",
        "--size_y", f"{float(box_size[1]):.3f}",
        "--size_z", f"{float(box_size[2]):.3f}",
        "--exhaustiveness", str(int(exhaustiveness)),
        "--cpu", str(int(cpu)),
        "--seed", str(int(seed)),
    ]
    try:
        result = subprocess.run(command, capture_output=True, text=True, timeout=timeout)
    except FileNotFoundError as exc:
        raise DockingError(f"Vina executable not found: {vina_exe}") from exc
    except subprocess.TimeoutExpired as exc:
        raise DockingError(f"Vina timed out after {timeout}s for {ligand_pdbqt.name}") from exc
    if result.returncode != 0:
        message = (result.stderr or result.stdout or "").strip()[-400:]
        raise DockingError(f"Vina failed for {ligand_pdbqt.name}: {message}")
    output_text = out_pdbqt.read_text(encoding="utf-8", errors="ignore") if out_pdbqt.is_file() else ""
    try:
        affinity = parse_vina_affinity(output_text or result.stdout)
    except ValueError as exc:
        raise DockingError(f"Vina produced no affinity for {ligand_pdbqt.name}") from exc
    return {"affinity": affinity, "output": str(out_pdbqt)}


def rank_results(rows: list[dict]) -> pd.DataFrame:
    """Sort docking rows by affinity (more negative is better) and add a 1-based rank."""

    if not rows:
        raise ValueError("no docking results to rank")
    frame = pd.DataFrame(rows)
    for column in ("drug_name", "affinity_kcal_mol"):
        if column not in frame.columns:
            raise ValueError(f"docking rows have no '{column}' column")
    values = frame["affinity_kcal_mol"].astype(float)
    if not np.isfinite(values).all():
        raise ValueError("docking rows contain non-finite affinities")
    frame["affinity_kcal_mol"] = values
    frame = frame.sort_values(["affinity_kcal_mol", "drug_name"], kind="mergesort").reset_index(drop=True)
    frame.insert(0, "rank", range(1, len(frame) + 1))
    return frame


def _vina_url(scr: dict) -> str:
    key = "vina_url_windows" if os.name == "nt" else "vina_url_linux"
    return str(scr.get(key) or scr.get("vina_url") or "")


def run_screening(
    settings: dict,
    force: bool = False,
    limit: int | None = None,
    target: str | None = None,
) -> dict:
    """Prepare receptor + ligands and rank a small drug library by Vina affinity."""

    started = time.perf_counter()
    scr = settings.get("screening") or {}
    paths = settings["paths"]
    target_uniprot = str(target or scr["target_uniprot"])
    target_name = str(scr.get("target_name") or target_uniprot)
    ext = ensure_dir(paths["external_dir"] / "screening")
    receptor_dir = ensure_dir(ext / "receptor")
    ligand_dir = ensure_dir(ext / "ligands")
    pose_dir = ensure_dir(ext / "poses")
    results_dir = ensure_dir(paths["results_dir"])

    drugs = [str(name) for name in (scr.get("drugs") or [])]
    if not drugs:
        raise ScreeningError("screening.drugs in config.yaml is empty")
    if limit is not None:
        limit = int(limit)
        if limit < 1:
            raise ValueError("limit must be positive")
        drugs = drugs[:limit]

    obabel = find_obabel(scr.get("obabel_exe"))
    if not obabel:
        raise ScreeningError("obabel not found; install with 'pip install openbabel-wheel'")
    structure = fetch_alphafold_structure(target_uniprot, receptor_dir, force=force)
    pdb_path = ensure_pdb_structure(Path(structure["path"]), obabel, force=force)
    residues = scr.get("pocket_residues") or [790, 796]
    if len(residues) != 2:
        raise ValueError("screening.pocket_residues must have two values [start, end]")
    center = pocket_center(pdb_path, int(residues[0]), int(residues[1]))
    box = scr.get("box_size") or [22.0, 22.0, 22.0]
    if len(box) != 3:
        raise ValueError("screening.box_size must have three values")
    box_size = tuple(float(value) for value in box)

    vina_exe = ensure_vina(paths["bins_dir"], _vina_url(scr), force=False)
    receptor_pdbqt = receptor_dir / f"{target_uniprot}_receptor.pdbqt"
    receptor_info = prepare_receptor(pdb_path, receptor_pdbqt, obabel, force=force)
    smiles_map = fetch_drug_smiles(drugs, ext / "drug_smiles.json", force=False)

    exhaustiveness = int(scr.get("exhaustiveness", 8))
    cpu = int(scr.get("cpu", 4))
    timeout = int(scr.get("timeout_seconds", 300))
    rows = []
    failed = []
    for name in drugs:
        ligand_path = ligand_dir / f"{_slug(name)}.pdbqt"
        pose_path = pose_dir / f"{_slug(name)}.pdbqt"
        try:
            prepare_ligand_from_smiles(smiles_map[name], ligand_path, obabel, force=force)
            result = run_vina(
                vina_exe,
                receptor_pdbqt,
                ligand_path,
                pose_path,
                center,
                box_size,
                exhaustiveness=exhaustiveness,
                cpu=cpu,
                timeout=timeout,
            )
            rows.append(
                {
                    "drug_name": name,
                    "smiles": smiles_map[name],
                    "affinity_kcal_mol": float(result["affinity"]),
                    "pose_file": _display_path(Path(result.get("output", pose_path))),
                }
            )
        except (ScreeningError, ValueError, KeyError) as exc:
            failed.append({"drug": name, "error": str(exc)[:300]})
    if not rows:
        raise ScreeningError(f"every ligand failed during screening: {failed[:2]}")

    table = rank_results(rows)
    csv_path = results_dir / f"screening_{target_uniprot}.csv"
    table.to_csv(csv_path, index=False)
    meta = {
        "target_uniprot": target_uniprot,
        "target_name": target_name,
        "receptor": {
            "path": _display_path(pdb_path),
            "model_entity_id": structure.get("model_entity_id"),
            "latest_version": structure.get("latest_version"),
            "global_plddt": structure.get("global_plddt"),
            "atoms": receptor_info.get("atoms"),
            "hydrogens": receptor_info.get("hydrogens"),
        },
        "pocket_residues": [int(residues[0]), int(residues[1])],
        "box_center": list(center),
        "box_size": list(box_size),
        "exhaustiveness": exhaustiveness,
        "cpu": cpu,
        "n_drugs_requested": len(drugs),
        "n_drugs_docked": int(len(table)),
        "failed": failed,
        "duration_seconds": round(time.perf_counter() - started, 2),
    }
    meta_path = results_dir / f"screening_{target_uniprot}_meta.json"
    write_json(meta_path, meta)
    return {
        **meta,
        "results_csv": _display_path(csv_path),
        "meta_json": _display_path(meta_path),
        "top": table.head(5).to_dict(orient="records"),
    }
