# DeepFRI environment (PPD-10)

Verified on 2026-12-13 on Windows 11, Docker Desktop 27.5.1, 4 CPU cores,
4 GB of memory given to Docker. No GPU.

## Versions that work

| Component | Version | Note |
| --- | --- | --- |
| Base image | `python:3.8-slim` | DeepFRI README tests Python 3.7; 3.8 works |
| TensorFlow | `tensorflow-cpu==2.13.1` | Keras 2.13.1, CPU only |
| NumPy | `1.24.3` | 1.24.4 conflicts with TF 2.13.1 (needs `<=1.24.3`) |
| h5py | `3.9.0` | reads the `.hdf5` weights |
| Biopython | `1.81` | PDB reading helpers |
| scikit-learn | `1.3.2` | imported by `deepfrier.utils` |
| matplotlib | `3.7.5` | imported by `deepfrier.DeepFRI` |
| pandas | `2.0.3` | Parquet tables |
| pyarrow | `12.0.1` | Parquet tables |
| DeepFRI code | commit `3bd6c7eae67894ccedbe1117e33b3abe544bca71` | pinned in the Dockerfile |
| Weights | `newest_trained_models.tar.gz` (CPU release) | 872 MB, sha256 `5eeb6de4962910b1e25efe963f6ae7fcad898bd5c519e2c387e171fc5993733c` |

The GPU weights (`trained_models.tar.gz`) also download, but we run CPU only.

## Build

```bash
docker build -t protein3d-deepfri:0.1 ./docker/deepfri
```

- Image size: 592 MB.
- Build time: a few minutes on a cold pip cache, 1–2 minutes when the pip
  layer is cached. Not measured exactly.
- The image does not contain the weights. Mount them: `-v "$PWD/models":/models`.

## Run

```bash
docker run --rm \
  -v "$PWD":/workspace -v "$PWD/models":/models \
  protein3d-deepfri:0.1 \
  python -m deepfri_infer --dataset-version v1.0-demo100
```

- `python -m deepfri_infer --dry-run` checks inputs and does not import
  TensorFlow, so it also runs in a plain Python environment.
- `docker compose run --rm deepfri ...` uses the same image and mounts.

## Measured speed (CPU, 4 cores)

| Step | Time |
| --- | --- |
| Load one GCN model (hdf5) | 2–7 s |
| Predict one protein, one namespace (after warm-up) | about 1.2–1.5 s |
| Predict one protein, MF + BP + CC | about 4 s |
| 100 proteins, 3 namespaces | see `.task/PPD-10/plan.md` |

## Limits

- **Length**: default `--max-length 1500`. Longer proteins keep the first 1500
  residues and get `truncated = true`. The contact map is cut the same way.
- **Missing C-alpha**: PPD-8 already drops these residues, so the sequence and
  the matrix keep the same order and length.
- **Chain**: PPD-7 keeps one chain per protein, so DeepFRI gets one chain. It
  does not merge several chains.
- **Input shape**: the model expects `(1, L, L)` adjacency and `(1, L, 26)`
  one-hot sequence. The diagonal (self-loop) is set to 1.
- **Memory**: the contact map is L×L float32. 1500 residues needs about 9 MB
  per matrix; 100 proteins run one at a time, so RAM stays small.
- **Score threshold**: only the top `--top-k` GO terms (default 10) are stored.
  The DeepFRI default cut-off of 0.1 is not applied at write time.

## Batch inference image (PPD-11)

`protein3d-deepfri:0.2` adds what the Spark job needs:

| Component | Version | Note |
| --- | --- | --- |
| Java | `openjdk-17-jre-headless` (Debian slim) | Spark needs a JVM |
| PySpark | `3.5.3` | last line that supports Python 3.8 |
| PyYAML | `6.0.1` | reads `processing/deepfri_batch/config.yaml` |

- Image size: 989 MB (0.1 was 592 MB).
- `entrypoint.sh` is filtered with `sed -i 's/\r$//'` in the Dockerfile: a
  Windows checkout can add CRLF and break the shebang.
- Spark runs inside the container with `--master local[1]` or `local[2]`.
  With 4 GB for Docker, two executors stay under 1.8 GB.
- Numbers of the 100 protein demo run: `.task/PPD-11/plan.md` section 10.
