# Structure crawler (PPD-5)

Downloads mmCIF structures for human UniProt IDs.

The crawler tries RCSB PDB first. If there is no experimental structure, it
falls back to AlphaFold DB. Files and metadata are stored for PPD-7 and PPD-8.

## Layout

```
ingestion/
  config.yaml
  migrations/001_protein_records.sql
  structure_crawler/
    client.py    # RCSB + AlphaFold HTTP clients, retry, rate limit
    pipeline.py  # resolve -> download -> validate -> store -> record
    store.py     # atomic writes, sha256, manifest.json
    db.py        # PostgreSQL repository (protein_records)
    cli.py       # command line
  tests/
```

Downloaded data:

```
data/raw/<UNIPROT>/pdb_<PDB_ID>.cif        # or alphafold_<MODEL_ID>.cif
data/raw/<UNIPROT>/manifest.json
```

## Install

```bash
cd ingestion
python -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt
```

## Run

```bash
# create the table
python -m structure_crawler --init-db

# 100 proteins from a CSV (first column = UniProt ID)
python -m structure_crawler --input ids.csv --limit 100

# retry only the rows with status='failed'
python -m structure_crawler --input ids.csv --retry-failed

# no database (files only, for quick checks)
python -m structure_crawler --input ids.csv --limit 5 --dry-run
```

The job is idempotent. A protein with `status='downloaded'` and a matching
`sha256` is skipped. Failed proteins are recorded with `status='failed'` and
the error text, so `--retry-failed` can pick them up.

## Configuration

`config.yaml` holds URLs, timeouts, retry count, rate limit, worker count and
the database URL. These environment variables override it:

| Variable | Meaning |
| --- | --- |
| `DATABASE_URL` | PostgreSQL DSN |
| `CRAWLER_DATA_ROOT` | data volume path |
| `CRAWLER_WORKERS` | parallel downloads |
| `CRAWLER_RATE_LIMIT` | requests per second |
| `CRAWLER_MAX_CANDIDATES` | PDB entries checked per protein |
| `CRAWLER_TIMEOUT` | HTTP timeout in seconds |

## Docker

```bash
docker compose up -d postgres   # Postgres mở cổng 5434 trên máy
docker compose run --rm crawler --init-db
docker compose run --rm -v "$PWD/ids.csv:/tmp/ids.csv" crawler --input /tmp/ids.csv
```

## Tests

```bash
cd ingestion
python -m pytest -q
```

The tests use `httpx.MockTransport`, so they need no network and no database.

## Output contract for PPD-7

For each downloaded protein, `protein_records` has `uniprot_id`, `source`
(`pdb` or `alphafold`), `source_id`, `source_version`, `file_path`,
`file_sha256`, `status`, `attempts`, `error`, `downloaded_at`, `updated_at`.

`source_version` is the PDB release date or the AlphaFold model version. It is
never changed automatically, so a re-run stays reproducible.

## Annotation crawler (PPD-6)

Builds three Parquet tables from UniProt, GOA and STRING.

```bash
# all three sources
python -m annotation_crawler --source all

# one source
python -m annotation_crawler --source uniprot --limit 50
python -m annotation_crawler --source goa
python -m annotation_crawler --source string

# download source files again
python -m annotation_crawler --source all --refresh
```

Output under `data/interim/`:

```
proteins/part-*.parquet        uniprot_id, entry_name, gene_name, sequence, length
go_annotations/part-*.parquet  uniprot_id, go_id, go_name, namespace, evidence_code,
                               qualifier, is_negative, source, source_version, download_date
ppi_edges/part-*.parquet       protein_a, protein_b, combined_score, source,
                               source_version, download_date
data_stats.json                row counts, GO namespace and evidence ratios, edge coverage
sources.json                   source URL, version and download date
```

Rules:

- GOA rows keep only proteins present in the proteins table.
- STRING edges keep `combined_score >= 700` (configurable), are normalised so
  `protein_a < protein_b`, and have no self-loops.
- Source files are reused on the next run. Use `--refresh` to download again.

Tests:

```bash
python -m pytest -q
```

## PPD-7 — Parse mmCIF into residues

Reads the mmCIF files recorded in `protein_records` and writes one
residue-level Parquet table. Biotite parses each file; Biopython is the
fallback when Biotite cannot read it. A broken file is logged and the job
continues.

Install the extra dependencies and set the Python worker path (Spark needs it
on Windows when you use a virtual environment):

```bash
pip install -r processing/requirements.txt
export PYSPARK_PYTHON="$PWD/ingestion/.venv/Scripts/python.exe"
```

Run from `processing/`:

```bash
cd processing
python -m parse_cif                       # all downloaded files
python -m parse_cif --limit 20            # quick run
python -m parse_cif --ids-file my_ids.txt # only these UniProt IDs
python -m parse_cif --retry-errors        # parse only the proteins in _errors/
```

Options: `--data-root`, `--output`, `--errors-dir`, `--proteins`,
`--database-url`, `--partitions`, `--master`,
`--driver-memory`, `--shuffle-partitions`, `--json`.

Output under `ingestion/data/processed/residues/`:

```
source=*/uniprot_id_prefix=*/part-*.parquet
_summary.json            file/residue counts, mismatch count, duration
_errors/part-*.jsonl     one line per failed file with the reason
```

Columns of the residue table:

| Column | Meaning |
| --- | --- |
| `uniprot_id` | UniProt accession, joins with the PPD-6 `proteins` table |
| `source` | `pdb` or `alphafold` |
| `source_id` | PDB ID or AlphaFold model name |
| `chain_id` | Chain kept for this entry |
| `residue_index` | 1-based order in the kept chain |
| `residue_name` | 3-letter residue name |
| `residue_one_letter` | 1-letter code, `X` for unknown or modified residues |
| `ca_x`, `ca_y`, `ca_z` | Cα coordinates in Å, null when the residue has no Cα |
| `b_factor` | B-factor of the Cα atom |
| `plddt` | pLDDT from the B-factor column, only for `source = alphafold` |
| `is_missing_ca` | true when the residue has no Cα atom |
| `sequence_mismatch` | true when the residue count differs from `proteins.length` |

Rules:

- Only ATOM records and amino-acid HETATM records are kept. Water, ions and
  ligands are dropped.
- Only the first model is read.
- Only the chain with the most residues is kept; `chain_id` records which one.
- Alternate locations keep the atom with the highest occupancy; blank altloc
  wins a tie.
- `residue_index` follows the order of residues in the kept chain.

Tests (Spark runs in local mode):

```bash
cd processing
python -m pytest -q
```
