# PPD-15 — Export đồ thị PPI sang PyTorch Geometric

**Epic:** PPD-3 (PPI Graph Fusion) · **Nhãn:** `graph`, `spark` · **Trạng thái:** To Do
**Phụ thuộc:** [PPD-11](../PPD-11/plan.md), [PPD-14](../PPD-14/plan.md)
**Bàn giao cho:** [PPD-16](../PPD-16/plan.md), [PPD-17](../PPD-17/plan.md), [PPD-19](../PPD-19/plan.md)

## 1. Mục tiêu

Export đồ thị PPI từ JanusGraph sang định dạng PyTorch Geometric: `edge_index`, `node_feat` là embedding DeepFRI. Huấn luyện GNN ngoài JanusGraph để tránh chậm.

## 2. Phạm vi

### Trong phạm vi
- Script export chạy lại được, có kiểm tra số node/cạnh.
- File `Data` của PyG (`.pt`) kèm mapping `uniprot_id` ↔ node index.
- Tài liệu cách cập nhật dữ liệu khi PPI hoặc embedding đổi.

### Ngoài phạm vi
- Huấn luyện GNN → [PPD-16](../PPD-16/plan.md).
- Chạy Leiden → [PPD-17](../PPD-17/plan.md).
- Truy vấn đồ thị gốc → [PPD-14](../PPD-14/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-14](../PPD-14/plan.md) | Đi trước | Truy vấn subgraph, số node/cạnh nguồn |
| [PPD-11](../PPD-11/plan.md) | Đi trước | Bảng `embeddings` làm node feature |
| [PPD-9](../PPD-9/plan.md) | Đi trước | Bảng `splits` để gắn nhãn split cho từng node |
| [PPD-16](../PPD-16/plan.md) | Đi sau | Dùng `Data` để train GraphSAGE/GAT |
| [PPD-17](../PPD-17/plan.md) | Đi sau | Dùng cùng `edge_index` và trọng số cho Leiden |
| [PPD-20](../PPD-20/plan.md) | Đi sau | Cần mapping node ↔ cụm để trả về cụm của protein |

## 4. Thiết kế

### 4.1 Định dạng output
```
graph/exports/{version}/ppi_graph.pt
graph/exports/{version}/node_index.parquet   # uniprot_id, node_idx, split, in_mvp
graph/exports/{version}/meta.json            # số node, số cạnh, version, thời gian
```

### 4.2 Nội dung `Data`
| Thuộc tính | Kiểu | Ghi chú |
| --- | --- | --- |
| `x` | float32 `[N, D]` | Embedding DeepFRI, D = 1024 |
| `edge_index` | int64 `[2, E]` | Cả hai chiều |
| `edge_attr` | float32 `[E, 1]` | `score` STRING chuẩn hóa về [0, 1] |
| `y` | float32 `[N, C]` | Nhãn GO đa nhãn (có thể để trống) |
| `train_mask`, `val_mask`, `test_mask` | bool `[N]` | Từ bảng `splits` |

### 4.3 Quy tắc export
- Node không có embedding: loại khỏi đồ thị, ghi số lượng bị loại.
- Cạnh nối tới node bị loại: bỏ theo.
- Đồ thị vô hướng: thêm cả `(i, j)` và `(j, i)`, loại trùng.
- Đánh số node theo `uniprot_id` đã sắp xếp để tái tạo được.

## 5. Các bước triển khai

### Step 1 — Truy vấn dữ liệu nguồn
- [ ] Lấy toàn bộ đỉnh `Protein` và cạnh `INTERACTS_WITH` từ JanusGraph.
- [ ] Nạp `embeddings` và `splits` từ volume.
- [ ] Kiểm tra tỉ lệ protein có embedding trong đồ thị.
- [ ] Ghi báo cáo protein thiếu embedding.

### Step 2 — Dựng `Data`
- [ ] Viết `graph_build/export.py` với hàm `build_data(nodes, edges, embeddings)`.
- [ ] Tạo mapping `uniprot_id -> node_idx` cố định, lưu Parquet.
- [ ] Chuẩn hóa `edge_attr` về [0, 1].
- [ ] Gắn mask train/val/test từ [PPD-9](../PPD-9/plan.md).

### Step 3 — Kiểm tra đồ thị
- [ ] So sánh số cạnh export với số cạnh nguồn (sau khi loại node thiếu embedding).
- [ ] Kiểm tra không có self-loop, không có cạnh trùng.
- [ ] Kiểm tra mọi node có `x` không NaN.
- [ ] Kiểm tra tổng mask bằng số protein trong `splits`.

### Step 4 — Đóng gói và version
- [ ] Ghi `meta.json` với số node, cạnh, version embedding, version dữ liệu.
- [ ] Đặt tên thư mục export theo version để giữ lịch sử.
- [ ] Giữ lại export cũ gần nhất để so sánh.
- [ ] Viết `docs/update_graph.md`: các bước khi có embedding hoặc PPI mới.

### Step 5 — Kiểm thử
- [ ] Test export trên đồ thị nhỏ 10 node tự tạo.
- [ ] Test protein thiếu embedding bị loại đúng.
- [ ] Test load lại bằng `torch.load` và kiểm tra shape.
- [ ] Đo thời gian export trên toàn bộ MVP.

## 6. Kiểm thử và kiểm chứng

- Số node/cạnh export khớp báo cáo từ [PPD-14](../PPD-14/plan.md).
- Mọi node có feature đúng số chiều.
- Mask không chồng lấn giữa train/val/test.
- Export chạy lại cho ra cùng kết quả với cùng input.

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Script export chạy lại được và có kiểm tra số node/cạnh.
- [ ] Có `Data` sẵn sàng cho train GNN.
- [ ] Có mapping node ↔ UniProt ID.
- [ ] Có tài liệu cập nhật dữ liệu.
- [ ] Bàn giao cho [PPD-16](../PPD-16/plan.md) và [PPD-17](../PPD-17/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Nhiều protein thiếu embedding | Đồ thị thưa | Báo cáo sớm, chạy lại [PPD-11](../PPD-11/plan.md) cho phần thiếu |
| Đồ thị quá lớn | Hết RAM khi train | Thu gọn về protein MVP hoặc dùng neighbor sampling |
| Node index đổi giữa lần export | Kết quả không so sánh được | Sắp xếp cố định, lưu `node_index.parquet` |
| Node cô lập sau khi loại | Học kém | Báo cáo số node bậc 0, cân nhắc giữ lại |

## 9. Câu hỏi mở

- Export toàn mạng STRING hay chỉ subgraph của protein MVP?
- Có dùng `edge_attr` làm trọng số trong GNN không?

## 10. Ghi chú nhận bàn giao từ PPD-14

- Export đồ thị dùng `from graph.queries import subgraph`; `subgraph(None, hops=0)` (hoặc `uids=None`) trả toàn bộ node/cạnh đã sắp xếp cố định; `subgraph(uids, hops)` trả đồ thị con cảm sinh. Node có `uniprot_id`, `gene_name`, `in_mvp`; cạnh có `protein_a < protein_b`, `score` 700–999. Xem `docs/graph_schema.md`.
