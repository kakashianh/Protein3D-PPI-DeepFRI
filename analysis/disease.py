"""Load disease-gene links from Orphanet product6 and OMIM mim2gene (PPD-17)."""

from __future__ import annotations

from pathlib import Path
from xml.etree import ElementTree

import pandas as pd

DISEASE_LINK_COLUMNS = [
    "gene_name",
    "disease_id",
    "disease_name",
    "disease_group",
    "omim_gene_mim",
]


def normalize_gene_name(name) -> str:
    """Upper-case gene symbols so UniProt and Orphanet names match."""
    if name is None or (isinstance(name, float) and pd.isna(name)):
        return ""
    return str(name).strip().upper()


def load_mim2gene(path: Path) -> pd.DataFrame:
    """Parse `mim2gene.txt`: approved symbol -> OMIM gene MIM entry.

    The file maps genes to OMIM entries. It is not a phenotype table.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"missing OMIM mim2gene file {path}")
    rows = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4 or parts[1] != "gene":
                continue
            mim, symbol = parts[0].strip(), normalize_gene_name(parts[3])
            if mim and symbol:
                rows.append({"gene_name": symbol, "omim_gene_mim": f"OMIM:{mim}"})
    frame = pd.DataFrame(rows, columns=["gene_name", "omim_gene_mim"])
    if frame.empty:
        raise ValueError(f"no OMIM gene rows in {path}")
    return frame.drop_duplicates().sort_values(["gene_name", "omim_gene_mim"]).reset_index(drop=True)


def load_orphanet_links(path: Path) -> pd.DataFrame:
    """Parse Orphanet product6 (`en_product6.xml`) gene-disorder associations."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"missing Orphanet product6 file {path}")
    root = ElementTree.parse(path).getroot()
    rows = []
    for disorder in root.iter("Disorder"):
        name = (disorder.findtext("Name") or "").strip()
        code = (disorder.findtext("OrphaCode") or "").strip()
        group = (disorder.findtext("DisorderGroup/Name") or "").strip()
        if not code or not name:
            continue
        for association in disorder.findall("DisorderGeneAssociationList/DisorderGeneAssociation"):
            gene = association.find("Gene")
            if gene is None:
                continue
            symbol = normalize_gene_name(gene.findtext("Smb"))
            if not symbol:
                continue
            rows.append(
                {
                    "gene_name": symbol,
                    "disease_id": f"ORPHA:{code}",
                    "disease_name": name,
                    "disease_group": group or "Disorder",
                }
            )
    frame = pd.DataFrame(
        rows, columns=["gene_name", "disease_id", "disease_name", "disease_group"]
    )
    if frame.empty:
        raise ValueError(f"no Orphanet gene-disease rows in {path}")
    return frame.drop_duplicates().reset_index(drop=True)


def load_disease_links(orphanet_path: Path, mim2gene_path: Path) -> tuple[pd.DataFrame, dict]:
    """Return one row per gene-disease link, with the OMIM gene entry if known."""
    links = load_orphanet_links(orphanet_path)
    mim = load_mim2gene(mim2gene_path)
    # A gene can have more than one OMIM entry; keep the lowest MIM for a stable join.
    mim_first = mim.sort_values("omim_gene_mim").drop_duplicates("gene_name")
    merged = links.merge(mim_first, on="gene_name", how="left")
    merged["omim_gene_mim"] = merged["omim_gene_mim"].fillna("")
    merged = merged[DISEASE_LINK_COLUMNS].drop_duplicates().reset_index(drop=True)
    genes_with_mim = merged.groupby("gene_name")["omim_gene_mim"].apply(lambda s: (s != "").any())
    stats = {
        "orphanet_disease_count": int(merged["disease_id"].nunique()),
        "disease_gene_count": int(merged["gene_name"].nunique()),
        "link_count": len(merged),
        "genes_with_omim_mim": int(genes_with_mim.sum()),
    }
    return merged, stats


def disease_flags(gene_names: list[str], links: pd.DataFrame) -> dict[str, bool]:
    """Map gene symbol -> True when it has at least one disease link."""
    disease_genes = set(links["gene_name"].astype(str))
    return {normalize_gene_name(name): normalize_gene_name(name) in disease_genes for name in gene_names}


def disease_ids_by_gene(links: pd.DataFrame) -> dict[str, set[str]]:
    """Map gene symbol -> set of disease ids (for the shared-disease criterion)."""
    result: dict[str, set[str]] = {}
    for gene_name, disease_id in zip(links["gene_name"], links["disease_id"]):
        result.setdefault(normalize_gene_name(gene_name), set()).add(str(disease_id))
    return result
