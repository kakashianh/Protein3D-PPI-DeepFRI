# PPD-19 — Thí nghiệm ablation: sequence / structure / PPI / fusion

**Epic:** PPD-4 (Evaluation & Serving) · **Nhãn:** `evaluation`, `model` · **Trạng thái:** To Do
**Phụ thuộc:** [PPD-9](../PPD-9/plan.md), [PPD-11](../PPD-11/plan.md), [PPD-13](../PPD-13/plan.md), [PPD-16](../PPD-16/plan.md), [PPD-18](../PPD-18/plan.md)
**Bàn giao cho:** [PPD-20](../PPD-20/plan.md) (chọn model cho demo), báo cáo cuối của epic PPD-4

## 1. Mục tiêu

Chạy 4 cấu hình và so sánh:
1. **Sequence-only**: ESM-2 + MLP.
2. **Structure-only**: DeepFRI + GO head ([PPD-13](../PPD-13/plan.md)).
3. **PPI-only**: node2vec trên đồ thị PPI + MLP.
4. **Fusion**: DeepFRI + GNN ([PPD-16](../PPD-16/plan.md)).

Mục đích là đo đóng góp của nhánh cấu trúc và nhánh PPI.

## 2. Phạm vi

### Trong phạm vi
- Chạy cả 4 cấu hình trên cùng split, cùng metric.
- Cùng quy trình chọn siêu tham số trên val.
- Bảng so sánh tự động, có độ lệch chuẩn.
- Báo cáo đóng góp của từng nhánh.

### Ngoài phạm vi
- API → [PPD-20](../PPD-20/plan.md).
- Cài đặt metric → [PPD-18](../PPD-18/plan.md).
- Cài đặt GNN và GO head → [PPD-16](../PPD-16/plan.md), [PPD-13](../PPD-13/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-9](../PPD-9/plan.md) | Đi trước | Split cố định cho cả 4 cấu hình |
| [PPD-6](../PPD-6/plan.md) | Đi trước | `proteins.sequence` cho ESM-2 |
| [PPD-11](../PPD-11/plan.md) | Đi trước | Embedding DeepFRI |
| [PPD-13](../PPD-13/plan.md) | Đi trước | Checkpoint và điểm của structure-only |
| [PPD-15](../PPD-15/plan.md) | Đi trước | Đồ thị PyG cho node2vec và GNN |
| [PPD-16](../PPD-16/plan.md) | Đi trước | Kết quả fusion |
| [PPD-18](../PPD-18/plan.md) | Đi trước | Module metric Fmax/AUPR/Smin |
| [PPD-20](../PPD-20/plan.md) | Đi sau | Chọn cấu hình tốt nhất cho API demo |

## 4. Thiết kế

### 4.1 Bảng cấu hình
| Mã | Tên | Feature | Model |
| --- | --- | --- | --- |
| A | sequence-only | ESM-2 embedding (mean pool) | MLP 2 lớp |
| B | structure-only | DeepFRI embedding | GO head của [PPD-13](../PPD-13/plan.md) |
| C | ppi-only | node2vec trên `edge_index` | MLP 2 lớp |
| D | fusion | DeepFRI + GNN | GraphSAGE/GAT của [PPD-16](../PPD-16/plan.md) |

### 4.2 Quy tắc công bằng
- Cùng `splits`, cùng `dataset_version`.
- Cùng danh sách GO term (lấy từ train của [PPD-9](../PPD-9/plan.md)).
- Cùng grid siêu tham số tương đương, cùng số seed (>= 3).
- Metric do [PPD-18](../PPD-18/plan.md) tính, không tự viết lại.

### 4.3 Output
```
experiments/ablation/configs/{A,B,C,D}.yaml
experiments/ablation/results/metrics.csv
experiments/ablation/results/ablation_table.md
experiments/ablation/results/contribution.md
```

## 5. Các bước triển khai

### Step 1 — Khung thí nghiệm
- [ ] Tạo `experiments/ablation/` với `run.py`, `configs/`, `report.py`.
- [ ] Chốt `dataset_version` và ghi vào mọi config.
- [ ] Viết hàm kiểm tra: 4 cấu hình dùng cùng split và cùng tập GO term.
- [ ] Thêm seed cố định theo config.

### Step 2 — Cấu hình A: sequence-only (ESM-2)
- [ ] Chạy ESM-2 trên `proteins.sequence`, lấy mean-pool embedding.
- [ ] Lưu `processed/esm2_embeddings/` kèm tên model và version.
- [ ] Train MLP 2 lớp với loss BCE, `pos_weight` như [PPD-13](../PPD-13/plan.md).
- [ ] Sinh điểm dự đoán cho cả ba split.

### Step 3 — Cấu hình B: structure-only
- [ ] Dùng checkpoint của [PPD-13](../PPD-13/plan.md) hoặc train lại theo cùng config.
- [ ] Ghi rõ nếu train lại, kèm seed và grid.
- [ ] Sinh điểm dự đoán từ bảng `go_head_predictions`.

### Step 4 — Cấu hình C: PPI-only (node2vec)
- [ ] Chạy node2vec trên `edge_index` (chiều 128, walk length 20, 10 walk/node).
- [ ] Lưu `processed/node2vec_embeddings/`.
- [ ] Train MLP cùng cấu trúc như cấu hình A.
- [ ] Ghi rõ protein bậc 0 được xử lý thế nào.

### Step 5 — Cấu hình D: fusion
- [ ] Dùng model và checkpoint của [PPD-16](../PPD-16/plan.md).
- [ ] Nếu cần train lại, dùng đúng grid và seed.
- [ ] Sinh điểm dự đoán cho cả ba split.

### Step 6 — Tổng hợp báo cáo
- [ ] Tính metric cho 4 cấu hình bằng module của [PPD-18](../PPD-18/plan.md).
- [ ] Sinh `ablation_table.md` tự động từ CSV.
- [ ] Tính đóng góp: `fusion - structure-only` cho nhánh PPI, `structure-only - sequence-only` cho nhánh cấu trúc.
- [ ] Viết `contribution.md` với kết luận và giới hạn của thí nghiệm.
- [ ] Kiểm tra bảng có mean và std trên >= 3 seed.

## 6. Kiểm thử và kiểm chứng

- Cả 4 cấu hình dùng cùng số protein test.
- Bảng sinh tự động, chạy lại cho cùng kết quả khi cùng seed.
- Có kiểm tra chéo: cấu hình B khớp kết quả của [PPD-13](../PPD-13/plan.md).
- Có kiểm tra chéo: cấu hình D khớp kết quả của [PPD-16](../PPD-16/plan.md).

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Bảng so sánh 4 cấu hình được tạo tự động.
- [ ] Cùng split và cùng metric cho cả 4 cấu hình.
- [ ] Báo cáo đóng góp của nhánh PPI và nhánh cấu trúc.
- [ ] Có kết quả đa seed kèm độ lệch chuẩn.
- [ ] Chọn cấu hình tốt nhất và bàn giao cho [PPD-20](../PPD-20/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| ESM-2 quá nặng | Không chạy được | Dùng bản nhỏ (8M/35M), chạy theo batch |
| node2vec thiếu node bậc 0 | Vector rỗng | Gán vector 0, ghi chú, hoặc bỏ khỏi đánh giá |
| Khác grid siêu tham số | So sánh lệch | Cùng grid, ghi rõ trong config |
| Test bị dùng để chọn | Kết quả sai | Chỉ dùng val, kiểm tra bằng script |

## 9. Câu hỏi mở

- Dùng bản ESM-2 nào (8M, 35M, 650M)?
- Có thêm cấu hình "structure + sequence" không có PPI không?

## 10. Ghi chú dùng module metric PPD-18

- Dùng `from evaluation import evaluate, load_labels, load_predictions` hoặc CLI `python -m evaluation --pred <file hoặc thư mục> --split test --out results/metrics.csv --markdown-out results/metrics.md --aupr-mode micro`.
- Chọn checkpoint và siêu tham số chỉ dùng val (early stopping theo `evaluation.metrics.fmax`); không dùng test.
- Fmax lúc chọn checkpoint chỉ tính trên tập GO term của model (giống `go_head`, ≥3 dương train). Báo cáo cuối dùng `python -m evaluation` trên mọi GO term của split để mọi cấu hình so sánh công bằng. Ghi rõ hai số này khác nhau.
- Ví dụ cách gọi cho từng namespace: `python -m evaluation --pred processed/<model>_predictions --namespaces MF --split test ...`.

## 11. Ghi chú nhận bàn giao từ PPD-15

- Export mới: `python -m graph_build.export --version v1.0-demo100 --namespace MF` (chạy từ gốc repo, dùng `ingestion/.venv`), mất khoảng 14–23 giây. Chạy lại khi PPI, embedding, splits hoặc nhãn đổi; xem `docs/update_graph.md`.
- Đầu ra `graph/exports/{version}/`: `ppi_graph.pt` (`torch_geometric.data.Data`: `x`, `edge_index`, `edge_attr`, `y`, `train_mask`, `val_mask`, `test_mask`), `node_index.parquet` (`uniprot_id`, `node_idx`, `split`, `in_mvp`), `meta.json` (số node/cạnh, `go_terms`, version), `missing_embeddings.txt`.
- Nạp: `torch.load("graph/exports/{version}/ppi_graph.pt", weights_only=False)`.
- Dữ liệu demo: 88 node (protein có embedding trong JanusGraph), 17 cạnh vô hướng (34 cạnh có hướng), 69 node bậc 0, mask 70/10/8, `x` 1536 chiều, `y` 236 GO term MF. Chỉ có embedding cho 88 protein nên đồ thị rất thưa; nêu rõ giới hạn khi báo cáo.
- Với BP/CC: export riêng bằng `--namespace BP` / `--namespace CC` và `--version` tương ứng.

## 12. Ghi chú nhận bàn giao từ PPD-16

- Predictions GNN (GraphSAGE, GAT) cho 3 namespace: `ingestion/data/processed/gnn_predictions/{model}/{namespace}/predictions.parquet` (format `uniprot_id, go_id, score, namespace, split, model_version`).
- Checkpoint + metadata: `models/gnn/{model}/{namespace}/checkpoint.pt`, `metrics.json`, `label_encoder.json`.
- Bảng so sánh baseline PPD-13 và GNN (module PPD-18, 8 test / 10 val protein có trong đồ thị): `results/gnn_comparison.csv`, `results/gnn_comparison.md`. Chạy lại toàn bộ: `cd processing && python -m gnn all`.
- Kết quả demo: MF GraphSAGE test Fmax 0,5217 vs baseline 0,4871; BP 0,1794 vs 0,1763; CC thấp hơn baseline (0,3011–0,3197 vs 0,3724). Không đủ kết luận do đồ thị chỉ có 17 cạnh / 69 node bậc 0.
- So sánh phải cùng tập protein và cùng tập GO term của split (xem `results/gnn_comparison.md`); code nằm ở `processing/gnn/`, chi tiết ở `processing/gnn/README.md`.


## 13. Ghi chú nhận bàn giao từ PPD-17

- Có bảng `clusters.parquet` (`uniprot_id`, `cluster_id`, `has_disease_gene`) và `cluster_stats.parquet` (`cluster_id`, `disease_ratio`, `is_abnormal`) trong `ingestion/data/processed/clusters/` để thêm cột "có cụm bệnh" vào ablation nếu cần.
- Tiêu chí cụm bất thường và kết quả demo: `docs/clusters.md`.
