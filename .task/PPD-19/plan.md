# PPD-19 — Thí nghiệm ablation: sequence / structure / PPI / fusion

**Epic:** PPD-4 (Evaluation & Serving) · **Nhãn:** `evaluation`, `model` · **Trạng thái:** Done (demo 100 protein, nhánh `feat/PPD-19-ablation`)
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
- [x] Tạo `experiments/ablation/` với `run.py`, `configs/`, `report.py`.
- [x] Chốt `dataset_version` và ghi vào mọi config.
- [x] Viết hàm kiểm tra: 4 cấu hình dùng cùng split và cùng tập GO term.
- [x] Thêm seed cố định theo config.

### Step 2 — Cấu hình A: sequence-only (ESM-2)
- [x] Chạy ESM-2 trên `proteins.sequence`, lấy mean-pool embedding.
- [x] Lưu `processed/esm2_embeddings/` kèm tên model và version.
- [x] Train MLP 2 lớp với loss BCE, `pos_weight` như [PPD-13](../PPD-13/plan.md).
- [x] Sinh điểm dự đoán cho cả ba split.

### Step 3 — Cấu hình B: structure-only
- [x] Dùng checkpoint của [PPD-13](../PPD-13/plan.md) hoặc train lại theo cùng config.
- [x] Ghi rõ nếu train lại, kèm seed và grid.
- [x] Sinh điểm dự đoán từ bảng `go_head_predictions`.

### Step 4 — Cấu hình C: PPI-only (node2vec)
- [x] Chạy node2vec trên `edge_index` (chiều 128, walk length 20, 10 walk/node).
- [x] Lưu `processed/node2vec_embeddings/`.
- [x] Train MLP cùng cấu trúc như cấu hình A.
- [x] Ghi rõ protein bậc 0 được xử lý thế nào.

### Step 5 — Cấu hình D: fusion
- [x] Dùng model và checkpoint của [PPD-16](../PPD-16/plan.md).
- [x] Nếu cần train lại, dùng đúng grid và seed.
- [x] Sinh điểm dự đoán cho cả ba split.

### Step 6 — Tổng hợp báo cáo
- [x] Tính metric cho 4 cấu hình bằng module của [PPD-18](../PPD-18/plan.md).
- [x] Sinh `ablation_table.md` tự động từ CSV.
- [x] Tính đóng góp: `fusion - structure-only` cho nhánh PPI, `structure-only - sequence-only` cho nhánh cấu trúc.
- [x] Viết `contribution.md` với kết luận và giới hạn của thí nghiệm.
- [x] Kiểm tra bảng có mean và std trên >= 3 seed.

## 6. Kiểm thử và kiểm chứng

- Cả 4 cấu hình dùng cùng số protein test.
- Bảng sinh tự động, chạy lại cho cùng kết quả khi cùng seed.
- Có kiểm tra chéo: cấu hình B khớp kết quả của [PPD-13](../PPD-13/plan.md).
- Có kiểm tra chéo: cấu hình D khớp kết quả của [PPD-16](../PPD-16/plan.md).

## 7. Định nghĩa hoàn thành (DoD)

- [x] Bảng so sánh 4 cấu hình được tạo tự động.
- [x] Cùng split và cùng metric cho cả 4 cấu hình.
- [x] Báo cáo đóng góp của nhánh PPI và nhánh cấu trúc.
- [x] Có kết quả đa seed kèm độ lệch chuẩn.
- [x] Chọn cấu hình tốt nhất và bàn giao cho [PPD-20](../PPD-20/plan.md).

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

## 14. Kết quả triển khai (PPD-19)

- Nhánh `feat/PPD-19-ablation` từ `main` (`2e9459e`). Code ở `experiments/ablation/`: `features.py` (ESM-2, node2vec), `data.py` (chuẩn bị dữ liệu, padding term, kiểm tra căn chỉnh), `runners.py` (A/C MLP, B GO head, D GraphSAGE), `report.py` (metric, bảng, đóng góp), `cli.py`, `config.yaml`, `configs/{A,B,C,D}.yaml`, `README.md`. CLI: `ingestion/.venv/Scripts/python.exe -m experiments.ablation all` (hoặc `features`, `train`, `report`).
- Thêm `transformers>=4.40,<5` (cài 4.57.6) vào `processing/requirements.txt`.
- Feature:
  - A: ESM-2 `facebook/esm2_t6_8M_UR50D@4.57.6`, mean pool token amino acid (bỏ cls/eos/pad), 320 chiều, 100 protein, chuỗi dài cắt đoạn ≤ 1024 (demo dài nhất 859 nên mỗi protein 1 đoạn). Lưu `ingestion/data/processed/esm2_embeddings/embeddings.parquet` + `meta.json`.
  - C: node2vec chiều 128, walk length 20, 10 walk/node, window 5, 5 negative, 10 epoch, lr 0,01, seed 0, p = q = 1, skip-gram. 88 node, 190 walk, 24.258 cặp; 69 node bậc 0 nhận vector 0 (19 node có vector khác 0). Lưu `ingestion/data/processed/node2vec_embeddings/embeddings.parquet` + `meta.json`.
- Train (CPU local, tổng khoảng 31 giây): A/C dùng đúng MLP và grid của PPD-13 (`hidden {256,512} × dropout {0.2,0.5} × lr {1e-3,5e-4}`, chọn trên val bằng seed 0, 3 seed 0/1/2, early stopping val Fmax của PPD-18); B train lại cấu hình tốt nhất PPD-13, D train lại GraphSAGE PPD-16, cả hai 3 seed. Kiểm tra chéo: điểm B khớp file `go_head_predictions` (lệch tối đa 0.0), điểm D khớp `gnn_predictions/graphsage` (lệch tối đa 0.0).
- Report: cùng 88 protein có trong đồ thị export (70 train / 10 val / 8 test) và cùng tập GO term (nhãn dương của 88 protein cả 3 split ∪ term của mọi model: MF 231, BP 476, CC 141 term); term model không dự đoán được gán điểm 0. Metric bằng `evaluation.evaluate` (PPD-18), AUPR micro. Chỉ dùng val để chọn siêu tham số và chọn cấu hình.

### Bảng kết quả (3 seed, mean ± std; đầy đủ ở `experiments/ablation/results/ablation_table.md`)

| Cấu hình | Tên | Namespace | Split | Fmax | AUPR | Smin |
| --- | --- | --- | --- | --- | --- | --- |
| A | sequence-only | MF | val | 0,3221 ± 0,0000 | 0,1717 ± 0,0102 | 0,8593 ± 0,0191 |
| A | sequence-only | MF | test | 0,4457 ± 0,0463 | 0,2761 ± 0,0236 | 0,7094 ± 0,0369 |
| B | structure-only | MF | val | 0,3221 ± 0,0000 | 0,1736 ± 0,0059 | 0,8458 ± 0,0000 |
| B | structure-only | MF | test | 0,4987 ± 0,0163 | 0,2875 ± 0,0191 | 0,6742 ± 0,0000 |
| C | ppi-only | MF | val | 0,3431 ± 0,0008 | 0,1079 ± 0,0076 | 0,9958 ± 0,0059 |
| C | ppi-only | MF | test | 0,5299 ± 0,0265 | 0,1827 ± 0,0207 | 0,8921 ± 0,0553 |
| D | fusion | MF | val | 0,3416 ± 0,0037 | 0,1773 ± 0,0188 | 0,8359 ± 0,0074 |
| D | fusion | MF | test | 0,5821 ± 0,0431 | 0,3037 ± 0,0221 | 0,6130 ± 0,0499 |
| A | sequence-only | BP | val | 0,0504 ± 0,0107 | 0,0270 ± 0,0053 | 1,0000 ± 0,0000 |
| A | sequence-only | BP | test | 0,0513 ± 0,0033 | 0,0137 ± 0,0007 | 1,0000 ± 0,0000 |
| B | structure-only | BP | val | 0,0487 ± 0,0027 | 0,0285 ± 0,0020 | 0,9969 ± 0,0043 |
| B | structure-only | BP | test | 0,0456 ± 0,0025 | 0,0150 ± 0,0023 | 1,0000 ± 0,0000 |
| C | ppi-only | BP | val | 0,0458 ± 0,0055 | 0,0211 ± 0,0002 | 1,0000 ± 0,0000 |
| C | ppi-only | BP | test | 0,0481 ± 0,0063 | 0,0134 ± 0,0004 | 1,0000 ± 0,0000 |
| D | fusion | BP | val | 0,0463 ± 0,0030 | 0,0238 ± 0,0009 | 1,0000 ± 0,0000 |
| D | fusion | BP | test | 0,0562 ± 0,0069 | 0,0131 ± 0,0007 | 1,0000 ± 0,0000 |
| A | sequence-only | CC | val | 0,4608 ± 0,0439 | 0,1864 ± 0,0098 | 0,8833 ± 0,0000 |
| A | sequence-only | CC | test | 0,4290 ± 0,0231 | 0,2673 ± 0,0454 | 0,9701 ± 0,0306 |
| B | structure-only | CC | val | 0,4624 ± 0,0545 | 0,2496 ± 0,0112 | 0,8253 ± 0,0514 |
| B | structure-only | CC | test | 0,4029 ± 0,0219 | 0,2580 ± 0,0123 | 0,9459 ± 0,0002 |
| C | ppi-only | CC | val | 0,4306 ± 0,0000 | 0,2072 ± 0,0038 | 0,9520 ± 0,0036 |
| C | ppi-only | CC | test | 0,3323 ± 0,0056 | 0,2395 ± 0,0063 | 0,9272 ± 0,0000 |
| D | fusion | CC | val | 0,4591 ± 0,0088 | 0,2540 ± 0,0122 | 0,9127 ± 0,0055 |
| D | fusion | CC | test | 0,2873 ± 0,0182 | 0,2204 ± 0,0143 | 0,9759 ± 0,0006 |

### Đóng góp (`experiments/ablation/results/contribution.md`)

| Namespace | Split | PPI (D − B): Fmax | PPI (D − B): AUPR | Cấu trúc (B − A): Fmax | Cấu trúc (B − A): AUPR |
| --- | --- | --- | --- | --- | --- |
| MF | val | +0,0195 | +0,0037 | +0,0000 | +0,0019 |
| MF | test | +0,0834 | +0,0162 | +0,0530 | +0,0114 |
| BP | val | −0,0025 | −0,0047 | −0,0016 | +0,0015 |
| BP | test | +0,0106 | −0,0019 | −0,0057 | +0,0013 |
| CC | val | −0,0033 | +0,0044 | +0,0016 | +0,0632 |
| CC | test | −0,1155 | −0,0376 | −0,0262 | −0,0093 |

- Chọn cấu hình cho PPD-20: **D (fusion)** vì mean val Fmax trên 3 namespace cao nhất (0,2823; AUPR 0,1517). Xếp sau: A 0,2778, B 0,2777, C 0,2732. Khoảng cách rất nhỏ, chỉ là demo.
- Kiểm tra chéo với số cũ: B seed 0 MF test Fmax 0,4871 (PPD-16 ghi baseline 0,4871); D seed 0 MF test Fmax 0,5217 (PPD-16 ghi GraphSAGE 0,5217). AUPR không trùng bảng PPD-16 vì PPD-19 dùng tập term cố định gồm toàn bộ GO term có nhãn của 88 protein cả 3 split (MF 231, BP 476, CC 141 term; PPD-16 chỉ tính term của từng split), nên nhiều term âm hơn và AUPR thấp hơn. Ghi rõ khi so với báo cáo cũ.
- Giới hạn: demo 100 protein, 1 split, đồ thị 17 cạnh vô hướng / 69 node bậc 0; A/B chọn siêu tham số trên 10 val protein (trùng 10 val của C/D), C/D chỉ có 70 train; A/B dự đoán 100 protein nhưng báo cáo trên 88 protein chung; ESM-2 bản 8M; node2vec p = q = 1. Khoảng cách giữa các cấu hình nhỏ hơn độ lệch chuẩn ở nhiều ô nên không đủ kết luận khoa học.
- Trả lời câu hỏi mở: dùng ESM-2 8M (nhẹ, chạy CPU); không thêm cấu hình "structure + sequence" ngoài bảng 4 cấu hình của plan.
- Test `processing/tests/test_ablation.py`: **8 passed** (mean pool bỏ token đặc biệt, ESM-2 cắt đoạn + trọng số, walk/node2vec tất định + node bậc 0 vector 0, chọn term + dataset chỉ train/val, format prediction + pad term + kiểm tra căn chỉnh, so khớp điểm, chạy MLP ghi predictions + tái lập, báo cáo + chọn cấu hình theo val + đóng góp).
- Chạy lại `features --force` cho cùng embedding, `report` cho cùng `metrics.csv`. Tổng thời gian một lượt: features 36,5 giây; train khoảng 31 giây; report khoảng 2 giây.
- Đầu ra: `experiments/ablation/results/{metrics.csv,ablation_table.md,contribution.md}`, predictions `ingestion/data/processed/ablation_predictions/{A,B,C,D}/{namespace}/predictions_seed{seed}.parquet`, checkpoint + metrics `models/ablation/{A,B,C,D}/{namespace}/`, log `ingestion/data/processed/ablation/{A,B,C,D}/{namespace}/`.
- Review PR #24: `features.py` dùng chung `_save_embedding_table`, node2vec gán vector 0 theo node không có walk và ghi `n_isolated_zero`/`n_nonzero_vectors` từ đồ thị; `cli.py` kiểm tra `dataset_version` ở cả 4 config, cache feature chỉ dùng khi `meta.json` khớp model/tham số (không thì tự tính lại), `--namespaces`/`--seeds` mặc định lấy từ `config.yaml`; `report.py` kiểm tra căn chỉnh cho mọi seed (không chỉ seed đầu), bảng chọn cấu hình lấy từ `configs` (`feature`/`model`) và sắp theo val Fmax giảm dần; `runners.py` gom helper seed rows, ghi metrics và kiểm tra chéo B/D; bỏ biến thừa; thêm test val-only selection và lỗi split sai. Chạy lại `all`: `metrics.csv`/`ablation_table.md` không đổi, B/D vẫn lệch 0.0.
