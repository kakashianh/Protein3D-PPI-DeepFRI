# data_split (PPD-9)

Chia protein thành train/val/test theo cụm MMseqs2. Cả cụm nằm trong một split, nên protein giống nhau không bị tách sang hai split.

## Đầu vào

- `ingestion/data/interim/proteins`: `uniprot_id`, `sequence`, `length`.
- `ingestion/data/interim/go_annotations`: nhãn GO và `evidence_code`.
- Danh sách ID: mặc định là protein có contact map trong `processed/contacts`, hoặc truyền `--ids-file`.

## Chạy

```bash
cd processing
python -m data_split --ids-file ../ingestion/data/demo_ids_100.csv --dataset-version v1.0-demo100
```

Mặc định chạy MMseqs2 trong Docker image `ghcr.io/soedinglab/mmseqs2` và mount `ingestion/data` vào `/data`. Muốn dùng binary trên máy thì thêm `--mmseqs /đường/dẫn/mmseqs`.

Tùy chọn chính:

- `--ratios 0.8,0.1,0.1`: tỉ lệ train/val/test.
- `--seed 0`: seed khi xáo cụm cùng kích thước.
- `--min-seq-id 0.3 --coverage 0.8 --cov-mode 0`: tham số `easy-cluster`.
- `--drop-evidence IEA`: bỏ nhãn theo evidence code.
- `--clusters <file>_cluster.tsv`: dùng lại kết quả cụm, không chạy lại MMseqs2.
- `--skip-leakage`: bỏ bước kiểm tra rò rỉ.
- `--allow-leak`: vẫn trả mã 0 khi phát hiện rò rỉ.
- `--no-database`: không ghi bảng `splits` trong PostgreSQL.

## Đầu ra (`ingestion/data/processed/splits/`)

| File | Nội dung |
| --- | --- |
| `proteins.fasta` | FASTA đem đi cluster |
| `splits.parquet` | `uniprot_id`, `cluster_id`, `split`, `dataset_version`, `seed` |
| `go_annotations_filtered.parquet` | nhãn GO sau khi lọc evidence code, có cột `ipi_flag` |
| `label_filter.yaml` | cấu hình lọc nhãn để tái tạo |
| `label_distribution.json` | số protein, nhãn, GO term mỗi split theo namespace MF/BP/CC |
| `leakage_report.txt` | kết quả `easy-search` giữa các cặp split |
| `metadata.json` | phiên bản MMseqs2, dòng lệnh, seed, hash đầu vào, checksum split, thời gian |
| `mmseqs/clusters_cluster.tsv` | kết quả cụm gốc |

Bảng PostgreSQL `splits` có cùng cột. Mỗi lần chạy xóa và ghi lại các dòng của `dataset_version` đang dùng.

## Kiểm tra rò rỉ

Job chạy `mmseqs easy-search` cho ba cặp `val`/`test` với `train` và `test` với `val`. Cặp nào vượt 30% identity và 80% coverage của query thì ghi vào báo cáo. Có rò rỉ thì lệnh trả mã 1 (trừ khi thêm `--allow-leak`).

## Tái tạo

Cùng đầu vào, cùng seed và cùng phiên bản MMseqs2 cho ra cùng `split_checksum` trong `metadata.json`.

## Test

```bash
cd processing && pytest -q tests/test_data_split.py tests/test_data_split_job.py
```
