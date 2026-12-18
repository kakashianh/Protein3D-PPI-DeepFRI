# PPD-15 — Export đồ thị PPI sang PyTorch Geometric

**Epic:** PPD-3 (PPI Graph Fusion) · **Nhãn:** `graph`, `spark` · **Trạng thái:** Xong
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
| `x` | float32 `[N, D]` | Embedding DeepFRI của namespace đã chọn (mặc định MF), D = 1536 |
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
- [x] Lấy toàn bộ đỉnh `Protein` và cạnh `INTERACTS_WITH` từ JanusGraph.
- [x] Nạp `embeddings` và `splits` từ volume.
- [x] Kiểm tra tỉ lệ protein có embedding trong đồ thị.
- [x] Ghi báo cáo protein thiếu embedding.

### Step 2 — Dựng `Data`
- [x] Viết `graph_build/export.py` với hàm `build_data(nodes, edges, embeddings)`.
- [x] Tạo mapping `uniprot_id -> node_idx` cố định, lưu Parquet.
- [x] Chuẩn hóa `edge_attr` về [0, 1].
- [x] Gắn mask train/val/test từ [PPD-9](../PPD-9/plan.md).

### Step 3 — Kiểm tra đồ thị
- [x] So sánh số cạnh export với số cạnh nguồn (sau khi loại node thiếu embedding).
- [x] Kiểm tra không có self-loop, không có cạnh trùng.
- [x] Kiểm tra mọi node có `x` không NaN.
- [x] Kiểm tra tổng mask bằng số protein trong `splits`.

### Step 4 — Đóng gói và version
- [x] Ghi `meta.json` với số node, cạnh, version embedding, version dữ liệu.
- [x] Đặt tên thư mục export theo version để giữ lịch sử.
- [x] Giữ lại export cũ gần nhất để so sánh.
- [x] Viết `docs/update_graph.md`: các bước khi có embedding hoặc PPI mới.

### Step 5 — Kiểm thử
- [x] Test export trên đồ thị nhỏ 10 node tự tạo.
- [x] Test protein thiếu embedding bị loại đúng.
- [x] Test load lại bằng `torch.load` và kiểm tra shape.
- [x] Đo thời gian export trên toàn bộ MVP.

## 6. Kiểm thử và kiểm chứng

- Số node/cạnh export khớp báo cáo từ [PPD-14](../PPD-14/plan.md).
- Mọi node có feature đúng số chiều.
- Mask không chồng lấn giữa train/val/test.
- Export chạy lại cho ra cùng kết quả với cùng input.

## 7. Định nghĩa hoàn thành (DoD)

- [x] Script export chạy lại được và có kiểm tra số node/cạnh.
- [x] Có `Data` sẵn sàng cho train GNN.
- [x] Có mapping node ↔ UniProt ID.
- [x] Có tài liệu cập nhật dữ liệu.
- [x] Bàn giao cho [PPD-16](../PPD-16/plan.md) và [PPD-17](../PPD-17/plan.md).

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

## 11. Kết quả triển khai

- Nhánh `feat/PPD-15-graph-export` từ `main` (đã có PPD-14).
- Code: `graph_build/__init__.py`, `graph_build/export.py` (`load_embeddings`, `load_splits`, `load_labels`, `normalize_score`, `build_data`, `validate_data`, `export_graph`, CLI `python -m graph_build.export`).
- Dùng `graph.queries.subgraph(None, url=...)` của PPD-14 để lấy toàn bộ đồ thị.
- Tài liệu: `docs/update_graph.md` (cách export lại khi PPI, embedding, split hoặc nhãn đổi).
- Test: `processing/tests/test_graph_export.py` (11 test, chạy không cần JanusGraph): đồ thị nhỏ 10 node, loại protein thiếu embedding, cạnh trùng/ngược chiều/self-loop, chuẩn hóa score, mask, nhãn GO, `torch.save`/`torch.load`, tính tất định, dữ liệu hỏng.
- Thêm `torch_geometric>=2.5,<3` vào `processing/requirements.txt` (đã cài 2.8.1 trong `ingestion/.venv`).
- `graph/exports/` được thêm vào `.gitignore` (file sinh ra, chạy lại lệnh export để tạo).

### Chạy thật trên dữ liệu demo (`--version v1.0-demo100 --namespace MF`)

| Mục | Kết quả |
| --- | --- |
| Node nguồn trong JanusGraph | 15.987 |
| Cạnh nguồn trong JanusGraph | 228.949 |
| Protein có embedding trong đồ thị | 88 (trong 100 protein MVP PPD-11) |
| Node bị loại vì thiếu embedding | 15.899 (ghi trong `missing_embeddings.txt`) |
| Cạnh bị bỏ theo node thiếu embedding | 228.932 |
| Cạnh vô hướng còn lại | 17 |
| Cạnh có hướng (`edge_index`) | 34 |
| Node bậc 0 (cô lập) | 69 |
| Kích thước `x` | `[88, 1536]`, float32, không NaN |
| `y` | `[88, 236]`, float32, 236 GO term MF |
| Mask train / val / test | 70 / 10 / 8 (tổng 88, không chồng lấn) |
| Thời gian export | 14,3 giây (truy vấn JanusGraph 13,7 giây); lần đầu 22,7 giây (truy vấn 21,9 giây) do cache lạnh |
| Loại node trong đồ thị | 1 self-loop, 0 cặp trùng |

Kiểm tra file `graph/exports/v1.0-demo100/`: `ppi_graph.pt` nạp lại bằng `torch.load(..., weights_only=False)` cho `Data(x=[88, 1536], edge_index=[2, 34], edge_attr=[34, 1], y=[88, 236], num_nodes=88)`; `node_index.parquet` 88 dòng; `meta.json` ghi đủ version, embedding version, GO term, thời gian.

Trả lời câu hỏi mở:

- Export theo quy tắc mục 4.3: chỉ giữ node có embedding, nên đồ thị demo còn 88 node và 17 cạnh (rất thưa). Khi có embedding cho nhiều protein hơn thì export sẽ dày hơn.
- Chọn embedding theo `--namespace` (MF, BP, CC); mỗi lần export ghi vào một version riêng (ví dụ `v1.0-demo100-MF`, `v1.0-demo100-BP`, `v1.0-demo100-CC`). `edge_attr` đã có sẵn để PPD-16 thử dùng làm trọng số.

## 12. Ghi chú bàn giao cho PPD-16, PPD-17, PPD-19

- Đọc dữ liệu: `data = torch.load("graph/exports/{version}/ppi_graph.pt", weights_only=False)`; mapping node: `node_index.parquet` (`uniprot_id`, `node_idx`, `split`, `in_mvp`); metadata + `go_terms`: `meta.json`.
- Chạy lại export khi đổi dữ liệu: xem `docs/update_graph.md`; export MF mất khoảng 14–23 giây, trong đó gần hết là truy vấn JanusGraph.
- `edge_index` đã có cả hai chiều, sắp theo `(src, dst)`, không self-loop, không trùng; `edge_attr` = `(score - 700) / 299` trong `[0, 1]`.
- `y` có nhãn GO dương của namespace đã export; hiện dữ liệu demo chỉ có embedding cho 88 protein nên đồ thị export rất nhỏ (88 node, 17 cạnh, 69 node bậc 0). Cần nói rõ giới hạn này khi huấn luyện GNN.

## 13. Review PR #21

- `graph_build/export.py`:
  - Sửa lỗi đọc embedding thật: file parquet PPD-11 không có cột `model_name` (chỉ có thư mục partition `model_name=...`); `_read_parquet` giờ đọc thêm cột từ tên thư mục partition, `load_embeddings` vẫn báo lỗi nếu bảng không có `model_name` ở cột hay thư mục.
  - `build_data`: kiểm tra thêm số node (giữ + loại = nguồn) và số cạnh (giữ + bỏ + self-loop + trùng = nguồn) ngay sau khi lọc.
  - `validate_data`: tạo `set(pairs)` một lần thay vì mỗi vòng lặp; kiểm tra `y` hữu hạn và chỉ chứa 0/1.
  - `export_graph`: `meta.json` và summary dùng `stats["source_edge_count"]` thống nhất.
  - Gọn tạo `edge_index` bằng hai list nguồn/đích.
- Test `processing/tests/test_graph_export.py`: bỏ đoạn tạo rồi xóa `P9` thừa trong `_small_graph`; dữ liệu test embedding không có cột `model_name` giống dữ liệu thật; thêm test cạnh có đầu mút không phải node, test `validate_data` bắt `y` khác 0/1 và mask chồng lấn, test `export_graph` ghi đủ file với `subgraph` giả lập. **13 passed**.
- Chạy lại export thật MF: đúng 88 node / 17 cạnh vô hướng (34 cạnh có hướng), 69 node bậc 0, `x` [88, 1536], `y` [88, 236], mask 70/10/8, 12,2 giây (truy vấn 11,7 giây); `embedding_info` giữ đủ `dataset_version`, `inference_version`, `structure_source`.
- Sửa tiêu đề mục 10 trùng trong plan (kết quả thành mục 11, bàn giao thành mục 12).
