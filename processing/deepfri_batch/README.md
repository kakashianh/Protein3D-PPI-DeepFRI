# deepfri_batch — batch DeepFRI inference on PySpark (PPD-11)

Runs the pretrained DeepFRI models from [PPD-10](../deepfri_infer/README.md) on
every protein that has a PPD-7 residue table row and a PPD-8 contact map. Spark
spreads the UniProt IDs over partitions and calls the model inside
`mapInPandas`. A failure on one protein becomes an error row, and the rest of
the batch still runs.

## Setup

Use the image from PPD-10, rebuilt with Java and PySpark:

```bash
docker build -t protein3d-deepfri:0.2 ./docker/deepfri
```

The weights are mounted at `/models`, not baked into the image (872 MB). See
`docs/env_deepfri.md`.

## Run

```bash
docker run --rm -v "$PWD":/workspace -v "$PWD/models":/models \
  protein3d-deepfri:0.2 python -m deepfri_batch \
  --dataset-version v1.0-demo100 --master 'local[2]' --partitions 4
```

Check the plan without Spark or TensorFlow:

```bash
python -m deepfri_batch --dry-run --json
```

Defaults live in `config.yaml` (paths, dataset version, batch size, partitions).
Command line flags win over the file. Main flags:

| Flag | Default | Note |
| --- | --- | --- |
| `--ids-file` | `.task/PPD-5/demo_ids_100.csv` | one UniProt ID per line |
| `--dataset-version` | `v1.0-demo100` | rows of the PPD-9 `splits` table |
| `--partitions` | `4` | Spark partitions; one per worker core |
| `--batch-size` | `16` | proteins per pandas batch inside a partition |
| `--master` | `local[*]` | Spark master |
| `--force` | off | ignore the cache and predict every protein again |
| `--limit` | none | run only the first N proteins |

## Design

- The driver reads the protein IDs and the PPD-9 splits. Each partition reads
  its own residue rows with pyarrow, and rebuilds the sequence in contact-map
  order (residues with `is_missing_ca` are dropped).
- One `DeepFRIPredictor` per ontology per worker process is cached in
  `udf._MODEL_CACHE`, so the model loads once per executor, not once per
  protein.
- Contact maps are the PPD-8 `.npy` maps, read per protein. A pair with
  different lengths goes to `inference_errors` and does not stop the batch.
- Proteins longer than `--max-length` (default 1500) keep their first residues
  and are marked `truncated = true`.
- `inference_version` is the base name plus a short hash of `model_config.json`
  and the weight file names and sizes. A new weight set gives a new version,
  so old rows are never mixed with new ones.
- The workers write the Parquet parts themselves (pyarrow), partitioned by
  `model_name`. Spark's own writer is not used, which also keeps Windows out of
  the picture.
- On the next run, proteins that already have an embedding with the same
  `inference_version` are skipped. `--force` removes the old output first.

## Output (`ingestion/data/processed/deepfri_batch/`)

```
embeddings/model_name=DeepFRI-GCN-MF/part-*.parquet
embeddings/model_name=DeepFRI-GCN-BP/part-*.parquet
embeddings/model_name=DeepFRI-GCN-CC/part-*.parquet
go_predictions/model_name=.../part-*.parquet
inference_errors.parquet
_manifest.json
```

`embeddings`: `uniprot_id`, `embedding` (list<float32>, 1536, L2 norm),
`structure_source`, `length`, `truncated`, `split`, `dataset_version`,
`inference_version`, and `model_name` from the partition folder. Read it with
`pyarrow.dataset` or `pandas.read_parquet` on the folder.

`go_predictions`: `uniprot_id`, `namespace`, `go_id`, `go_name`, `score`,
`split`, `dataset_version`, `inference_version`, `model_name` (partition).

`inference_errors.parquet`: `uniprot_id`, `error_type`, `message`.

`_manifest.json`: counts, model versions, Spark version, timings.

## Tests

```bash
cd processing && pytest -q tests/test_deepfri_batch.py
```

The tests use a fake predictor, so they need neither TensorFlow nor the
weights. The Spark test runs a real local session. The smoke test
(`test_deepfri_batch_smoke.py`) needs TensorFlow and the weights; run it inside
the image.
