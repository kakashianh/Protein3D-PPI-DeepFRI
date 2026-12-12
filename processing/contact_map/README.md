# Contact map job (PPD-8)

Turns the residue table from PPD-7 into residue contact edges. Two residues are
in contact when their Cα atoms are at most 10.0 Å apart. The edge table and the
dense matrix feed PPD-9 (splits), PPD-10 (inference samples) and PPD-11 (DeepFRI
input).

## Install

```bash
cd processing
pip install -r requirements.txt
```

The job uses the virtual environment in `ingestion/.venv` in this repo. Java 17
or newer is needed for Spark.

## Run

```bash
cd processing
python -m contact_map                          # edges only
python -m contact_map --save-all-matrices      # edges and one .npy per protein
python -m contact_map --json                   # summary as JSON
python -m contact_map --ids-file ids.txt --matrix-ids-file samples.txt
```

Defaults use `ingestion/data`:

| Flag | Default |
| --- | --- |
| `--residues` | `<data-root>/processed/residues` |
| `--output` | `<data-root>/processed/contacts` |
| `--errors-dir` | `<output>/_errors` |
| `--matrices-dir` | `<data-root>/processed/contact_maps` (only when matrices are requested) |
| `--threshold` | `10.0` (Å) |
| `--min-degree`, `--max-degree` | `1.0`, `50.0` (flag limits) |
| `--partitions` | one partition per 32 proteins |
| `--master` | `local[*]` |

## Input

The residue Parquet table from PPD-7. The job reads `uniprot_id`,
`residue_index`, `ca_x`, `ca_y`, `ca_z` and `is_missing_ca` only.

Rules:
- Rows are sorted by `residue_index`.
- Rows with `is_missing_ca = true` are dropped.
- A protein with fewer than 2 usable Cα atoms is an error, not a contact map.

## Output layout

```
processed/contacts/
  uniprot_id_prefix=P0/part-<uuid>.parquet   # edge table
  _errors/part-<uuid>.jsonl                  # one JSON line per failed protein
  _stats/part-<uuid>.jsonl                   # one JSON line per good protein
  _summary.json                              # job totals
processed/contact_maps/<uniprot_id>.npy      # dense matrix, when requested
```

Files under `_errors` and `_stats` start with `_`, so a Parquet reader over
`processed/contacts/` skips them.

## Edge table

| Column | Type | Meaning |
| --- | --- | --- |
| `uniprot_id` | string | UniProt accession |
| `i` | int32 | first residue number, 0-based |
| `j` | int32 | second residue number, 0-based, always `j > i` |
| `distance` | float64 | Cα–Cα distance in Å, `<= threshold` |

- Each undirected pair appears once, so the table has no `(j, i)` twin.
- No self loop: `i != j`.
- `i` and `j` are 0-based positions after the missing-Cα rows are dropped. They
  are contiguous (`0 .. L-1`) and match the rows and columns of the `.npy`
  matrix. The original `residue_index` stays in the residue table if you need it.
- `distance` is kept so a graph edge can use it as a weight. Only the
  `P00001.npy`-style matrix is binary.

Example rows:

```
uniprot_id  i   j  distance
P00533      0   1  3.82
P00533      0   2  7.61
```

## Matrix `.npy`

- `float32`, shape `L x L`, where `L` is the number of usable residues.
- Symmetric: `M[i, j] == M[j, i]`.
- Binary: `1.0` when the pair is a contact, `0.0` otherwise.
- Diagonal is `1.0` (every residue touches itself). The edge table has no self
  loop, so `M = 1` on the diagonal and `edges["i"] != edges["j"]` stay two
  views of the same graph.
- Row and column `k` is residue `k` of the edge table.

```python
import numpy as np

m = np.load("processed/contact_maps/P00533.npy")
assert m.shape == (269, 269) and m.dtype == np.float32
assert np.array_equal(m, m.T) and m.diagonal().all()
```

## Summary

`_summary.json` holds `proteins_total`, `proteins_ok`, `proteins_failed`,
`residues_total`, `edges_total`, `mean_degree`, `threshold`,
`flagged_proteins`, `duration_seconds` and `errors` (UniProt ID and reason).

A protein is flagged when its mean degree (twice the edge count over the residue
count) is below `--min-degree` or above `--max-degree`. A flagged protein is
still written.

## Tests

```bash
cd processing
pytest -q
```
