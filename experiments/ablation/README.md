# PPD-19 — Ablation: sequence / structure / PPI / fusion

Code đặt ở `experiments/ablation/` (chạy từ gốc repo, dùng `ingestion/.venv`).
So sánh 4 cấu hình trên cùng split PPD-9, cùng metric PPD-18:

| Mã | Tên | Feature | Model |
| --- | --- | --- | --- |
| A | sequence-only | ESM-2 `facebook/esm2_t6_8M_UR50D`, mean pool token amino acid | MLP 2 lớp |
| B | structure-only | DeepFRI embedding (PPD-11) | GO head của PPD-13 |
| C | ppi-only | node2vec trên `edge_index` của export PPD-15 | MLP 2 lớp |
| D | fusion | DeepFRI embedding + PPI | GraphSAGE của PPD-16 |

## Chạy

```bash
ingestion/.venv/Scripts/python.exe -m experiments.ablation all
# từng bước:
ingestion/.venv/Scripts/python.exe -m experiments.ablation features  # thêm --force để tính lại
ingestion/.venv/Scripts/python.exe -m experiments.ablation train
ingestion/.venv/Scripts/python.exe -m experiments.ablation report
```

- `features`: tính ESM-2 embedding (mean pool, cắt chuỗi dài thành đoạn ≤ `max_position_embeddings - 2`) và node2vec (chiều 128, walk length 20, 10 walk/node, skip-gram, p = q = 1). Có cache; cache chỉ được dùng khi `meta.json` khớp model/ tham số trong config, nếu không sẽ tự tính lại. Dùng `features --force` (hoặc `all --force`) để tính lại.
- `train`: A/C train MLP bằng đúng code `go_head` (cùng grid `hidden {256,512} × dropout {0.2,0.5} × lr {1e-3,5e-4}`, early stopping theo val Fmax của PPD-18, seed 0/1/2); B train lại cấu hình tốt nhất của PPD-13 theo 3 seed; D train lại GraphSAGE của PPD-16 theo 3 seed. B và D kiểm tra chéo điểm dự đoán với file gốc (sai lệch tối đa < 1e-5).
- `report`: tính Fmax/AUPR/Smin (AUPR micro) bằng `evaluation.evaluate` cho từng seed; phần tử chung là 88 protein có trong đồ thị (70 train / 10 val / 8 test) và cùng tập GO term (nhãn của split ∪ term của mọi model). Term thiếu được gán điểm 0.

## Đầu ra

- `experiments/ablation/configs/{A,B,C,D}.yaml`: cấu hình từng mã.
- `ingestion/data/processed/esm2_embeddings/embeddings.parquet` + `meta.json`: ESM-2 embedding 320 chiều cho 100 protein.
- `ingestion/data/processed/node2vec_embeddings/embeddings.parquet` + `meta.json`: node2vec 128 chiều cho 88 node; node bậc 0 (69 node) nhận vector 0.
- `ingestion/data/processed/ablation_predictions/{A,B,C,D}/{namespace}/predictions_seed{seed}.parquet`: điểm theo format PPD-18.
- `models/ablation/{A,B,C,D}/{namespace}/checkpoint.pt` + `metrics.json`, log ở `ingestion/data/processed/ablation/`.
- `experiments/ablation/results/metrics.csv`: mean ± std theo seed.
- `experiments/ablation/results/ablation_table.md`: bảng so sánh.
- `experiments/ablation/results/contribution.md`: đóng góp nhánh PPI (`D - B`), nhánh cấu trúc (`B - A`), cấu hình chọn cho PPD-20.

## Lưu ý

- `--namespaces` và `--seeds` (trước subcommand, dạng `MF,BP,CC` / `0,1,2`) mặc định lấy từ `config.yaml`.
- Mọi config `configs/{A,B,C,D}.yaml` phải có `dataset_version` khớp `config.yaml`.
- Chỉ dùng val để chọn siêu tham số và chọn cấu hình; test chỉ báo cáo.
- Đây là tập demo 100 protein, đồ thị rất thưa (17 cạnh vô hướng, 69/88 node bậc 0), nên kết quả chỉ minh hoạ pipeline.
- Cần cài `transformers` (đã có trong `processing/requirements.txt`) và mạng lần đầu để tải ESM-2 8M.
