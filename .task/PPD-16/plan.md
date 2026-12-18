# PPD-16 — Huấn luyện GNN (GraphSAGE/GAT) dự đoán nhãn GO trên PPI

**Epic:** PPD-3 (PPI Graph Fusion) · **Nhãn:** `graph`, `model` · **Trạng thái:** Xong trên tập demo 88 protein
**Phụ thuộc:** [PPD-9](../PPD-9/plan.md), [PPD-13](../PPD-13/plan.md), [PPD-15](../PPD-15/plan.md)
**Bàn giao cho:** [PPD-19](../PPD-19/plan.md), [PPD-20](../PPD-20/plan.md), [PPD-18](../PPD-18/plan.md)

## 1. Mục tiêu

Huấn luyện GraphSAGE hoặc GAT để dự đoán đa nhãn GO. Node feature là embedding DeepFRI. So sánh với baseline GO head ở [PPD-13](../PPD-13/plan.md) trên cùng split.

## 2. Phạm vi

### Trong phạm vi
- Model GraphSAGE và GAT, phân loại đa nhãn theo namespace.
- Train/val/test theo bảng `splits`.
- Kết quả đa seed (ít nhất 3) kèm độ lệch chuẩn.
- Báo cáo Fmax và AUPR trên test (dùng module của [PPD-18](../PPD-18/plan.md)).

### Ngoài phạm vi
- Export đồ thị → [PPD-15](../PPD-15/plan.md).
- Baseline sequence-only (ESM-2) → [PPD-19](../PPD-19/plan.md).
- Bảng ablation tổng hợp → [PPD-19](../PPD-19/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-15](../PPD-15/plan.md) | Đi trước | `Data` PyG: `x`, `edge_index`, mask |
| [PPD-9](../PPD-9/plan.md) | Đi trước | `splits` và nhãn GO đã lọc |
| [PPD-13](../PPD-13/plan.md) | Đi trước | Baseline structure-only để so sánh |
| [PPD-18](../PPD-18/plan.md) | Đi sau | Tính Fmax, AUPR, Smin theo chuẩn CAFA |
| [PPD-19](../PPD-19/plan.md) | Đi sau | Cấu hình "fusion" trong bảng ablation dùng kết quả này |
| [PPD-17](../PPD-17/plan.md) | Song song | Dùng chung đồ thị và embedding |
| [PPD-20](../PPD-20/plan.md) | Đi sau | Có thể dùng checkpoint để dự đoán trong API |

## 4. Thiết kế

### 4.1 Kiến trúc
```
GraphSAGE: SAGEConv(D, 256) -> ReLU -> Dropout -> SAGEConv(256, 256) -> ReLU -> Linear(256, C)
GAT:       GATConv(D, 4 heads) -> ELU -> Dropout -> GATConv(...) -> Linear(..., C)
```
- Loss: `BCEWithLogitsLoss`, có `pos_weight`.
- Train minh bạch: chỉ dùng `train_mask` để tính loss, `val_mask` để early stopping.

### 4.2 So sánh công bằng
- Dùng đúng `Data` từ [PPD-15](../PPD-15/plan.md), không đổi mask.
- So sánh với [PPD-13](../PPD-13/plan.md) trên cùng tập test, cùng module metric của [PPD-18](../PPD-18/plan.md).
- Ghi rõ: GNN có thêm thông tin hàng xóm, nên chênh lệch phản ánh đóng góp của PPI.

### 4.3 Output
```
models/gnn/{model}/{namespace}/checkpoint.pt
models/gnn/{model}/{namespace}/metrics.json
processed/gnn_predictions/{model}/{namespace}.parquet
```

### 4.4 Môi trường train và kích thước

- Colab free: GPU T4 16 GB, RAM khoảng 12 GB, phiên khoảng 12 giờ.
- Tập demo 100 protein. Đồ thị con lấy từ mạng PPI 228.949 cạnh, nên rất nhỏ và vừa RAM Colab free.
- Chỉ cần đưa lên: `embeddings` (khoảng 0,4 MB cho 100 protein), `edge_index`, nhãn GO và mask của `splits`. Không cần raw mmCIF hay `.npy`.
- Với 100 protein, train 3 seed xong trong vài phút. Ghi lại thời gian mỗi seed.
- Kết quả GNN với 100 protein chỉ là minh hoạ pipeline, không dùng để kết luận PPI có giúp hay không.

## 5. Các bước triển khai

### Step 1 — Chuẩn bị môi trường
- [x] Thêm PyTorch Geometric vào môi trường train (không cần trong image DeepFRI).
- [x] Load `Data` từ [PPD-15](../PPD-15/plan.md), kiểm tra shape và mask.
- [x] Tạo `models/gnn/` với `train.py`, `model.py`, `config.yaml`.
- [x] Cố định seed cho torch, numpy, và split.

### Step 2 — Cài đặt model
- [x] Viết lớp GraphSAGE 2 layer với chuẩn hóa đầu ra.
- [x] Viết lớp GAT 2 layer với số head cấu hình được.
- [x] Thêm tùy chọn `--model graphsage|gat`.
- [x] Kiểm tra forward pass với batch nhỏ trước khi train.

### Step 3 — Train
- [x] Train chỉ trên `train_mask`, đánh giá trên `val_mask` mỗi epoch.
- [x] Early stopping theo val Fmax (hoặc val AUPR), patience 20.
- [x] Lưu checkpoint tốt nhất, log loss và metric theo epoch.
- [x] Train riêng cho MF, BP, CC.

### Step 4 — Đa seed
- [x] Chạy ít nhất 3 seed cho cấu hình tốt nhất.
- [x] Ghi mean và std của Fmax, AUPR trên test.
- [x] Lưu danh sách seed vào `metrics.json`.

### Step 5 — So sánh với baseline
- [x] Lấy điểm test của [PPD-13](../PPD-13/plan.md), tính metric bằng cùng module.
- [x] Lập bảng so sánh baseline và GNN.
- [x] Ghi kết luận: PPI có giúp hay không, theo từng namespace.
- [x] Gửi số liệu cho [PPD-19](../PPD-19/plan.md).

### Step 6 — Kiểm thử
- [x] Test model trên đồ thị 20 node tự tạo, loss giảm.
- [x] Test protein bậc 0 không gây lỗi.
- [x] Test load checkpoint và sinh lại đúng điểm.
- [x] Kiểm tra không dùng test trong early stopping.

## 6. Kiểm thử và kiểm chứng

- Fmax trên test ổn định qua 3 seed.
- GNN tốt hơn baseline không dùng graph (với 100 protein chỉ là minh hoạ, chưa đủ để kết luận).
- Không rò rỉ: model không thấy nhãn hoặc đặc trưng của test.
- Kết quả lưu đủ để [PPD-19](../PPD-19/plan.md) dựng bảng ablation.

## 7. Định nghĩa hoàn thành (DoD)

- [x] Có checkpoint cho GraphSAGE và/hoặc GAT ở cả ba namespace.
- [x] Báo cáo Fmax và AUPR trên test, ghi rõ đây là demo 100 protein.
- [x] Có kết quả đa seed và độ lệch chuẩn.
- [x] Có bảng so sánh với baseline [PPD-13](../PPD-13/plan.md).
- [x] Bàn giao số liệu cho [PPD-19](../PPD-19/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Đồ thị lớn, hết RAM | Không train được | Neighbor sampling, chỉ dùng subgraph MVP |
| Over-smoothing | Kết quả kém | 2 layer, dropout, residual |
| Nhãn mất cân bằng | Đoán toàn âm | `pos_weight`, chọn ngưỡng theo val |
| So sánh không công bằng | Kết luận sai | Cùng split, cùng metric, cùng seed set |

## 9. Câu hỏi mở

- Chọn GraphSAGE hay GAT làm model chính?
- Có dùng `edge_attr` (score STRING) trong message passing không?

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

## 12. Kết quả triển khai

- Nhánh `feat/PPD-16-gnn` từ `main` (đã có PPD-15, commit `52f48b0`).
- Code đặt trong `processing/gnn/` (không đặt code trong `models/` vì `models/` bị `.gitignore`; `models/gnn/` chỉ chứa checkpoint): `data.py`, `model.py`, `train.py`, `predict.py`, `compare.py`, `cli.py`, `config.yaml`, `README.md`.
- CLI `python -m gnn train|predict|compare|all` (chạy từ `processing`).
- Export dùng cho 3 namespace: `graph/exports/v1.0-demo100-{MF,BP,CC}/` (chạy lại `graph_build.export --version v1.0-demo100-$ns --namespace $ns`).
- Thiết lập: GraphSAGE 2 lớp `SAGEConv` và GAT 2 lớp `GATConv` 4 head, LayerNorm trước lớp linear; hidden 128, dropout 0,2, Adam lr 1e-3, weight decay 1e-5, 200 epoch, patience 20, `pos_weight` chặn trên 20. Term của model: GO term có ≥3 dương trong `train_mask` của đồ thị export (MF 16, BP 14, CC 20 term).
- Train 2 model × 3 namespace × 3 seed (0,1,2). Early stopping và chọn seed theo val Fmax bằng `evaluation.metrics.fmax` (PPD-18), chỉ dùng `val_mask`; test chỉ tính sau khi train để báo cáo, không dùng chọn epoch/seed (có test chứng minh đổi nhãn test không đổi history/điểm).
- Predictions ghi theo format module PPD-18: `ingestion/data/processed/gnn_predictions/{model}/{namespace}/predictions.parquet` (`uniprot_id, go_id, score, namespace, split, model_version`), thay vì `{model}/{namespace}.parquet` trong thiết kế cũ, để `evaluation.load_predictions` đọc được thư mục.
- Checkpoint: `models/gnn/{model}/{namespace}/checkpoint.pt`, `metrics.json`, `label_encoder.json`; log: `ingestion/data/processed/gnn/{model}/{namespace}/train_seed{seed}.csv`, `metrics.json`.
- So sánh baseline PPD-13: `python -m gnn compare` ghi `results/gnn_comparison.csv` và `results/gnn_comparison.md`, dùng `evaluation.evaluate` trên đúng các protein có trong đồ thị export (8 test, 10 val) với cùng nhãn GO của split. Không dùng CLI `python -m evaluation` trực tiếp được vì 2/10 protein test không có embedding trong đồ thị nên không có trong predictions GNN.
- Test `processing/tests/test_gnn.py`: **12 passed** (forward cả 2 model, đồ thị rỗng cạnh/node bậc 0, loss giảm cho cả 2 model, reload checkpoint ra đúng điểm, đổi nhãn test không ảnh hưởng train/chọn, lọc term, kiểm tra export lệch mask, ghi predictions đúng format PPD-18, so sánh bằng module PPD-18).

### Thời gian (CPU local, 88 node, 17 cạnh vô hướng)

| Mục | Kết quả |
| --- | --- |
| Toàn bộ train 2 model × 3 namespace × 3 seed | 22,4 giây |
| Một cấu hình (1 model, 1 namespace, 3 seed) | 1,0–3,4 giây |
| Predict + compare | khoảng 1 giây |

### Kết quả val/test trên term của model (3 seed, mean ± std)

| Model | Namespace | Term | Val Fmax | Test Fmax | Test AUPR |
| --- | --- | --- | --- | --- | --- |
| GraphSAGE | MF | 16 | 0,9367 ± 0,0000 | 0,9146 ± 0,0528 | 0,8508 |
| GraphSAGE | BP | 14 | 0,3879 ± 0,0171 | 0,3664 ± 0,0648 | 0,1735 |
| GraphSAGE | CC | 20 | 0,6281 ± 0,0175 | 0,3506 ± 0,0166 | 0,2909 |
| GAT | MF | 16 | 0,9224 ± 0,0101 | 0,8534 ± 0,0153 | 0,7887 |
| GAT | BP | 14 | 0,3926 ± 0,0457 | 0,4050 ± 0,1024 | 0,2474 |
| GAT | CC | 20 | 0,5359 ± 0,0097 | 0,3870 ± 0,0309 | 0,3699 |

### So sánh với baseline PPD-13 (module PPD-18, mọi GO term có nhãn của split, 8 test / 10 val protein)

Ghi chú: số ở bảng trên chỉ tính trên term của model (16/14/20) nên cao hơn bảng dưới; bảng dưới tính trên mọi GO term có nhãn của split (ví dụ MF test 33–34 term) nên dùng để so sánh công bằng với baseline (giống ghi chú PPD-18/PPD-13). Với baseline PPD-13, đánh giá trên 8 protein test có trong đồ thị cho MF Fmax 0,4871 (trên đủ 10 protein test là 0,4888).

| Model | Namespace | Split | Fmax | AUPR | Smin | n_protein |
| --- | --- | --- | --- | --- | --- | --- |
| go-head-mlp-0.1 (baseline) | MF | test | 0,4871 | 0,3390 | 0,6742 | 8 |
| GraphSAGE | MF | test | 0,5217 | 0,3514 | 0,6742 | 8 |
| GAT | MF | test | 0,4871 | 0,3454 | 0,6742 | 8 |
| go-head-mlp-0.1 (baseline) | BP | test | 0,1763 | 0,0938 | 1,0000 | 8 |
| GraphSAGE | BP | test | 0,1794 | 0,0947 | 1,0000 | 8 |
| GAT | BP | test | 0,1794 | 0,1010 | 1,0000 | 8 |
| go-head-mlp-0.1 (baseline) | CC | test | 0,3724 | 0,3029 | 0,9461 | 8 |
| GraphSAGE | CC | test | 0,3011 | 0,2666 | 0,9763 | 8 |
| GAT | CC | test | 0,3197 | 0,2683 | 0,9823 | 8 |

Kết luận (chỉ là minh hoạ pipeline, không đủ để kết luận PPI có giúp hay không):

- MF: GraphSAGE hơn baseline nhẹ (Fmax 0,5217 so với 0,4871; AUPR 0,3514 so với 0,3390); GAT bằng Fmax baseline.
- BP: cả hai model GNN hơn baseline rất nhẹ (0,1794 so với 0,1763), gần như không đổi.
- CC: cả hai GNN thấp hơn baseline (0,3011–0,3197 so với 0,3724).
- Đồ thị demo chỉ còn 88/100 protein, 17 cạnh vô hướng, 69 node bậc 0 (chỉ 19 node có cạnh), nên thông tin hàng xóm rất ít. Kết quả trái chiều theo namespace là hợp lý và không đủ kết luận khoa học.

Trả lời câu hỏi mở:

- Model chính: GraphSAGE (đơn giản hơn, kết quả MF tốt hơn GAT, BP tương đương); vẫn lưu cả checkpoint GAT để PPD-19 so sánh.
- `edge_attr`: chưa dùng trong message passing; dữ liệu vẫn giữ trong export cho thí nghiệm sau.

## 13. Ghi chú bàn giao cho PPD-19 và PPD-20

- Best seed checkpoint: `models/gnn/{model}/{namespace}/checkpoint.pt`; metadata (terms, config, seed, val Fmax) ở `metrics.json` cùng thư mục và `label_encoder.json`.
- Predictions sẵn cho PPD-18/PPD-19: `ingestion/data/processed/gnn_predictions/{graphsage,gat}/{MF,BP,CC}/predictions.parquet`.
- Số liệu so sánh baseline và GNN: `results/gnn_comparison.csv`, `results/gnn_comparison.md`.
- Khi so sánh nhiều model phải dùng cùng tập protein (8 test / 10 val có trong đồ thị) và cùng tập GO term của split; không so số val Fmax lúc chọn checkpoint (chỉ trên term của model) với số đánh giá cuối (mọi term của split).
- Nếu có embedding cho nhiều protein hơn: chạy lại export PPD-15 rồi `python -m gnn all`; giữ nguyên grid/seed để so sánh.

## 14. Review PR #22

- `processing/gnn/data.py`:
  - Bỏ các trường/tham số thừa `uniprot_ids`, `all_y`, `edge_attr` khỏi `GraphDataset`/`prepare_dataset`/`load_dataset` (không dùng); giữ `all_terms` để báo cáo `n_terms_all`.
  - `validate_export`: kiểm tra thêm `x`/`y` phải 2 chiều, `y` hữu hạn và chỉ 0/1, `edge_index` không self-loop, `node_index.uniprot_id` không trùng.
- `processing/gnn/train.py`: thêm `__post_init__` cho `TrainConfig` để chặn `hidden`/`epochs`/`patience` < 1, `lr` ≤ 0, `weight_decay` < 0, `dropout` ngoài `[0, 1)`, `heads` < 1, `pos_weight_cap` < 1.
- `processing/gnn/predict.py`: đổi `model_name` sang chữ thường (tránh lệch thư mục checkpoint); kiểm tra checkpoint không có GO term trùng.
- `processing/gnn/compare.py`: thông báo lỗi thiếu file ghi rõ nguồn (baseline hoặc model nào).
- `processing/gnn/README.md`: ghi rõ đây là bài toán transductive (forward dùng feature/cạnh toàn đồ thị kể cả node test), nhưng không dùng nhãn val/test để tính loss/chọn checkpoint.
- Test `processing/tests/test_gnn.py`: thêm test `TrainConfig` chặn giá trị sai, test GAT `hidden` không chia hết cho `heads`, test `validate_export` bắt `y` khác 0/1, self-loop, `uniprot_id` trùng, và test điểm trong `predictions.parquet` khớp `predict_scores` của checkpoint. **13 passed**.
- Chạy lại `python -m gnn all` sau khi dọn: 19,5 giây, `results/gnn_comparison.csv` và `.md` không đổi (kết quả giống hệt lần trước).
