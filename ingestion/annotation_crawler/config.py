"""Configuration for the annotation crawler (PPD-6)."""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path

import yaml

PACKAGE_DIR = Path(__file__).resolve().parent
DEFAULT_CONFIG_PATH = PACKAGE_DIR.parent / "config.yaml"


@dataclass
class CrawlerSettings:
    page_size: int = 500
    max_pages: int = 0  # 0 = no limit
    string_score_threshold: int = 700
    timeout_seconds: float = 60.0
    retries: int = 3
    retry_wait_seconds: float = 1.0
    rate_limit_per_second: float = 5.0
    user_agent: str = "Protein3D-PPI-DeepFRI annotation-crawler/0.1"


@dataclass
class PathSettings:
    data_root: Path = Path("./data")
    raw_dir: str = "raw"
    interim_dir: str = "interim"


@dataclass
class SourceSettings:
    uniprot_search_url: str = (
        "https://rest.uniprot.org/uniprotkb/search"
        "?query=organism_id%3A9606%20AND%20reviewed%3Atrue"
        "&format=tsv&fields=accession,id,gene_names,sequence,length"
    )
    goa_gaf_url: str = "https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN/goa_human.gaf.gz"
    go_obo_url: str = "https://purl.obolibrary.org/obo/go/go-basic.obo"
    string_links_url: str = (
        "https://stringdb-downloads.org/download/protein.links.v12.0/"
        "9606.protein.links.v12.0.txt.gz"
    )
    string_aliases_url: str = (
        "https://stringdb-downloads.org/download/protein.aliases.v12.0/"
        "9606.protein.aliases.v12.0.txt.gz"
    )
    string_species: str = "9606"


@dataclass
class Config:
    crawler: CrawlerSettings = field(default_factory=CrawlerSettings)
    paths: PathSettings = field(default_factory=PathSettings)
    sources: SourceSettings = field(default_factory=SourceSettings)


def _section(data: dict, key: str) -> dict:
    value = data.get(key)
    return value if isinstance(value, dict) else {}


def load_config(path: str | Path | None = None) -> Config:
    """Load YAML config, then apply environment overrides."""
    config_path = Path(path) if path else DEFAULT_CONFIG_PATH
    data: dict = {}
    if config_path.is_file():
        with config_path.open("r", encoding="utf-8") as handle:
            data = yaml.safe_load(handle) or {}

    crawler = CrawlerSettings(**_section(data, "annotation_crawler"))
    paths_raw = _section(data, "paths")
    paths = PathSettings(
        data_root=Path(paths_raw.get("data_root", "./data")),
        raw_dir=paths_raw.get("raw_dir", "raw"),
        interim_dir=paths_raw.get("interim_dir", "interim"),
    )
    sources = SourceSettings(**_section(data, "sources"))

    if os.getenv("ANNOTATION_DATA_ROOT"):
        paths.data_root = Path(os.environ["ANNOTATION_DATA_ROOT"])
    if os.getenv("ANNOTATION_PAGE_SIZE"):
        crawler.page_size = int(os.environ["ANNOTATION_PAGE_SIZE"])
    if os.getenv("STRING_SCORE_THRESHOLD"):
        crawler.string_score_threshold = int(os.environ["STRING_SCORE_THRESHOLD"])

    return Config(crawler=crawler, paths=paths, sources=sources)
