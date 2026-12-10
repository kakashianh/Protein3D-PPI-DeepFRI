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
