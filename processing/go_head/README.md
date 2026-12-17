# PPD-13 — GO head trên embedding DeepFRI

MLP nhỏ cho từng namespace (MF, BP, CC), chỉ train lớp đầu trên embedding DeepFRI đã trích xuất ở PPD-11. Không fine-tune DeepFRI.

## Dữ liệu vào

- `ingestion/data/processed/deepfri_batch/embeddings/` (PPD-11): 100 protein × 3 namespace, 1536 chiều.
- `ingestion/data/processed/splits/splits.parquet` (PPD-9): 80 train / 10 val / 10 test.
- `ingestion/data/processed/splits/go_annotations_filtered.parquet` (PPD-9): nhãn GO đã lọc IEA.

## Cách làm

- Mỗi namespace một head. Term giữ lại nếu có ít nhất `min_positives` (mặc định 3) protein dương trong train.
- Kiến trúc: `Dropout -> Linear(1536, hidden) -> ReLU -> Dropout -> Linear(hidden, n_go)`.
- Loss `BCEWithLogitsLoss` có `pos_weight = neg/pos` (chặn trên 20), Adam, weight decay `1e-5`.
- Grid nhỏ trên **val** (`hidden` 256/512, `dropout` 0.2/0.5, `lr` 1e-3/5e-4); không dùng test.
- Cấu hình tốt nhất chạy 3 seed (0, 1, 2). Checkpoint lưu seed có val Fmax cao nhất.
- Early stopping và chọn checkpoint theo val Fmax, tính bằng `evaluation.metrics.fmax` của [PPD-18](../../.task/PPD-18/plan.md) (chuẩn CAFA: precision trung bình trên protein có dự đoán ở ngưỡng `t`). Module này chỉ thấy các GO term của head (`min_positives` trong train); PPD-18 đánh giá trên mọi term của split nên số val Fmax của hai nơi khác nhau.
- Dữ liệu train chỉ nạp `train` và `val`; test không vào dataset lúc train. `load_splits` báo lỗi nếu một protein nằm ở 2 split hoặc split lạ.

## Chạy

```bash
cd processing
python -m go_head train      # grid + 3 seed, ghi models/go_head và log
python -m go_head predict    # ghi điểm cho cả train/val/test
```

Tùy chọn: `--min-positives`, `--seeds`, `--epochs`, `--patience`, `--namespaces`, `--grid` (trong `config.yaml`).

## Đầu ra

- `models/go_head/{namespace}/checkpoint.pt`, `metrics.json`, `label_encoder.json` (thư mục `models/` không commit).
- `ingestion/data/processed/go_head/{namespace}/grid_results.csv`, `train_seed{0,1,2}.csv`, `metrics.json`.
- `ingestion/data/processed/go_head_predictions/{namespace}/predictions.parquet`: `uniprot_id, go_id, score, namespace, split, model_version`.
- `ingestion/data/processed/go_head_predictions/{namespace}/top_terms.csv`: top 5 GO term cho mỗi protein để kiểm tra tay.

## Môi trường

Cài thêm PyTorch CPU bản 2.5.1 (bản mới hơn 2.15.0 lỗi nạp `shm.dll` trên Windows này): `pip install --index-url https://download.pytorch.org/whl/cpu torch==2.5.1`.
