# deepfri_infer — pretrained DeepFRI inference (PPD-10)

Runs the pretrained DeepFRI GCN models on the PPD-7 residue table and the
PPD-8 contact maps. Writes protein embeddings and GO scores per split of
`v1.0-demo100`.

## Setup

1. Download the CPU weights (872 MB) once:

```bash
mkdir -p models/deepfri && cd models/deepfri
curl -LO https://users.flatironinstitute.org/~renfrew/DeepFRI_data/newest_trained_models.tar.gz
sha256sum newest_trained_models.tar.gz   # 5eeb6de4962910b1e25efe963f6ae7fcad898bd5c519e2c387e171fc5993733c
tar xzf newest_trained_models.tar.gz
```

`models/` is in `.gitignore`. The image mounts it at `/models`.

2. Build the image:

```bash
docker build -t protein3d-deepfri:0.1 ./docker/deepfri
# or: docker compose run --rm --build deepfri python -m deepfri_infer --help
```

## Run

Inside the image (TensorFlow 2.13, DeepFRI commit `3bd6c7e`):

```bash
docker run --rm -v "$PWD":/workspace -v "$PWD/models":/models protein3d-deepfri:0.1 \
  python -m deepfri_infer \
  --ids-file .task/PPD-5/demo_ids_100.csv \
  --dataset-version v1.0-demo100 \
  --sample-output docs/samples/deepfri_output.json
```

Check inputs only, without TensorFlow:

```bash
python -m deepfri_infer --dry-run --json
```

## Input rules

- `sequence`: one-letter codes from `residues`, sorted by `residue_index`.
  Residues with `is_missing_ca` are dropped, so the sequence matches the
  contact map shape. Letters outside the DeepFRI alphabet become `X`.
- `contact_map`: `contact_maps/<uniprot_id>.npy`. PPD-8 maps are binary 0/1 at
  10 Å; a float distance map is thresholded at `--cmap-threshold` (10 Å).
  The diagonal is set to 1 (self-loop) before the model call.
- A pair with different lengths is written to `inference_errors.parquet` and
  skipped; other proteins still run.
- Proteins longer than `--max-length` (default 1500) keep their first
  `max_length` residues and are marked `truncated = true`.

## Output (`processed/deepfri/`)

`embeddings.parquet`

| Column | Type | Note |
| --- | --- | --- |
| `uniprot_id` | string | |
| `model_name` | string | `DeepFRI-GCN-MF` and so on |
| `embedding` | list<float32> | sum over residues of `GCNN_concatenate`, L2-normalised |
| `structure_source` | string | `pdb` or `alphafold` |
| `length` | int | residues used |
| `truncated` | bool | |
| `split` | string | from the PPD-9 `splits` table |
| `dataset_version` | string | |
| `inference_version` | string | |

`go_predictions.parquet`: `uniprot_id`, `namespace`, `go_id`, `go_name`,
`score`, `model_name`, `split`, `dataset_version`, `inference_version`.
Only the top `--top-k` terms (default 10) are written.

`inference_errors.parquet`: `uniprot_id`, `error_type`, `message`.

`metadata.json`: counts, model versions, timings.

## Tests

```bash
cd processing && pytest -q tests/test_deepfri_infer.py
```

The tests use a fake model, so they do not need TensorFlow or the weights.
