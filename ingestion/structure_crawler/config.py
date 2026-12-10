"""Configuration for the structure crawler.

Values come from ``config.yaml``. Environment variables override individual
values so the same image can run in different environments.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path

import yaml

PACKAGE_DIR = Path(__file__).resolve().parent
DEFAULT_CONFIG_PATH = PACKAGE_DIR.parent / "config.yaml"


@dataclass
class CrawlerSettings:
    timeout_seconds: float = 30.0
    retries: int = 3
    retry_wait_seconds: float = 1.0
    rate_limit_per_second: float = 5.0
    workers: int = 4
    max_pdb_candidates: int = 5
    user_agent: str = "Protein3D-PPI-DeepFRI structure-crawler/0.1"


@dataclass
class PathSettings:
    data_root: Path = Path("./data")
    raw_dir: str = "raw"


@dataclass
class NetworkSettings:
    rcsb_search_url: str = "https://search.rcsb.org/rcsbsearch/v2/query"
    rcsb_entry_url: str = "https://data.rcsb.org/rest/v1/core/entry"
    rcsb_file_url: str = "https://files.rcsb.org/download"
    alphafold_prediction_url: str = "https://alphafold.ebi.ac.uk/api/prediction"


@dataclass
class DatabaseSettings:
    url: str = "postgresql://crawler:crawler@localhost:5432/proteins"


@dataclass
class Config:
    crawler: CrawlerSettings = field(default_factory=CrawlerSettings)
    paths: PathSettings = field(default_factory=PathSettings)
    network: NetworkSettings = field(default_factory=NetworkSettings)
    database: DatabaseSettings = field(default_factory=DatabaseSettings)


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

    crawler = CrawlerSettings(**_section(data, "crawler"))
    paths_raw = _section(data, "paths")
    paths = PathSettings(
        data_root=Path(paths_raw.get("data_root", "./data")),
        raw_dir=paths_raw.get("raw_dir", "raw"),
    )
    network = NetworkSettings(**_section(data, "network"))
    database = DatabaseSettings(**_section(data, "database"))

    if os.getenv("DATABASE_URL"):
        database.url = os.environ["DATABASE_URL"]
    if os.getenv("CRAWLER_DATA_ROOT"):
        paths.data_root = Path(os.environ["CRAWLER_DATA_ROOT"])
    if os.getenv("CRAWLER_WORKERS"):
        crawler.workers = int(os.environ["CRAWLER_WORKERS"])
    if os.getenv("CRAWLER_RATE_LIMIT"):
        crawler.rate_limit_per_second = float(os.environ["CRAWLER_RATE_LIMIT"])
    if os.getenv("CRAWLER_MAX_CANDIDATES"):
        crawler.max_pdb_candidates = int(os.environ["CRAWLER_MAX_CANDIDATES"])
    if os.getenv("CRAWLER_TIMEOUT"):
        crawler.timeout_seconds = float(os.environ["CRAWLER_TIMEOUT"])

    return Config(
        crawler=crawler,
        paths=paths,
        network=network,
        database=database,
    )
