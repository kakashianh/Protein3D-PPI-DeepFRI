# PPD-16 — Huấn luyện GNN (GraphSAGE/GAT) dự đoán nhãn GO trên PPI

**Epic:** PPD-3 (PPI Graph Fusion) · **Nhãn:** `graph`, `model` · **Trạng thái:** To Do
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
- [ ] Thêm PyTorch Geometric vào môi trường train (không cần trong image DeepFRI).
- [ ] Load `Data` từ [PPD-15](../PPD-15/plan.md), kiểm tra shape và mask.
- [ ] Tạo `models/gnn/` với `train.py`, `model.py`, `config.yaml`.
- [ ] Cố định seed cho torch, numpy, và split.

### Step 2 — Cài đặt model
- [ ] Viết lớp GraphSAGE 2 layer với chuẩn hóa đầu ra.
- [ ] Viết lớp GAT 2 layer với số head cấu hình được.
- [ ] Thêm tùy chọn `--model graphsage|gat`.
- [ ] Kiểm tra forward pass với batch nhỏ trước khi train.

### Step 3 — Train
- [ ] Train chỉ trên `train_mask`, đánh giá trên `val_mask` mỗi epoch.
- [ ] Early stopping theo val Fmax (hoặc val AUPR), patience 20.
- [ ] Lưu checkpoint tốt nhất, log loss và metric theo epoch.
- [ ] Train riêng cho MF, BP, CC.

### Step 4 — Đa seed
- [ ] Chạy ít nhất 3 seed cho cấu hình tốt nhất.
- [ ] Ghi mean và std của Fmax, AUPR trên test.
- [ ] Lưu danh sách seed vào `metrics.json`.

### Step 5 — So sánh với baseline
- [ ] Lấy điểm test của [PPD-13](../PPD-13/plan.md), tính metric bằng cùng module.
- [ ] Lập bảng so sánh baseline và GNN.
- [ ] Ghi kết luận: PPI có giúp hay không, theo từng namespace.
- [ ] Gửi số liệu cho [PPD-19](../PPD-19/plan.md).

### Step 6 — Kiểm thử
- [ ] Test model trên đồ thị 20 node tự tạo, loss giảm.
- [ ] Test protein bậc 0 không gây lỗi.
- [ ] Test load checkpoint và sinh lại đúng điểm.
- [ ] Kiểm tra không dùng test trong early stopping.

## 6. Kiểm thử và kiểm chứng

- Fmax trên test ổn định qua 3 seed.
- GNN tốt hơn baseline không dùng graph (với 100 protein chỉ là minh hoạ, chưa đủ để kết luận).
- Không rò rỉ: model không thấy nhãn hoặc đặc trưng của test.
- Kết quả lưu đủ để [PPD-19](../PPD-19/plan.md) dựng bảng ablation.

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Có checkpoint cho GraphSAGE và/hoặc GAT ở cả ba namespace.
- [ ] Báo cáo Fmax và AUPR trên test, ghi rõ đây là demo 100 protein.
- [ ] Có kết quả đa seed và độ lệch chuẩn.
- [ ] Có bảng so sánh với baseline [PPD-13](../PPD-13/plan.md).
- [ ] Bàn giao số liệu cho [PPD-19](../PPD-19/plan.md).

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
