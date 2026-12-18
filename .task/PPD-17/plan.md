# PPD-17 — Phát hiện cụm protein (Leiden) và đối chiếu OMIM/Orphanet

**Epic:** PPD-3 (PPI Graph Fusion) · **Nhãn:** `analysis`, `graph` · **Trạng thái:** To Do
**Phụ thuộc:** [PPD-12](../PPD-12/plan.md), [PPD-14](../PPD-14/plan.md), [PPD-15](../PPD-15/plan.md)
**Bàn giao cho:** [PPD-20](../PPD-20/plan.md), [PPD-19](../PPD-19/plan.md)

## 1. Mục tiêu

Chạy Leiden trên đồ thị PPI có trọng số. Trọng số cạnh là độ tương đồng embedding. Với mỗi cụm, tính tỉ lệ protein có liên kết bệnh (OMIM/Orphanet) và liệt kê cụm bất thường.

## 2. Phạm vi

### Trong phạm vi
- Chạy Leiden (hoặc Louvain để so sánh) trên `edge_index` + trọng số.
- Thống kê cụm: kích thước, mật độ, số gene bệnh, tỉ lệ.
- Tiêu chí "bất thường" rõ ràng, có ghi lại.
- Đối chiếu với OMIM/Orphanet bằng mapping gene bệnh.

### Ngoài phạm vi
- Dự đoán nhãn GO → [PPD-16](../PPD-16/plan.md).
- Truy vấn cụm qua API → [PPD-20](../PPD-20/plan.md).
- Nạp đồ thị → [PPD-14](../PPD-14/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-15](../PPD-15/plan.md) | Đi trước | `Data` PyG và `node_index.parquet` |
| [PPD-14](../PPD-14/plan.md) | Đi trước | Đồ thị PPI nguồn, truy vấn lân cận |
| [PPD-12](../PPD-12/plan.md) | Đi trước | Embedding để tính trọng số tương đồng |
| [PPD-20](../PPD-20/plan.md) | Đi sau | Trả cụm Leiden của protein trong API |
| [PPD-19](../PPD-19/plan.md) | Đi sau | Bảng ablation có thể thêm cột "có cụm bệnh" |
| [PPD-6](../PPD-6/plan.md) | Đi trước | `gene_name` để map sang OMIM/Orphanet |

## 4. Thiết kế

### 4.1 Trọng số cạnh
- `w_ij = cosine(e_i, e_j)` chuẩn hóa về [0, 1].
- Kết hợp với score STRING: `w = α * cosine + (1 - α) * score/1000`, α mặc định 0.5.
- Ghi α vào config; thử α = 0, 0.5, 1 trong phần kiểm tra.

### 4.2 Chạy Leiden
- Dùng `leidenalg` với `RBConfigurationVertexPartition` (có trọng số).
- Chạy `n_iterations=-1` (đến hội tụ), `seed` cố định, lặp 10 lần lấy kết quả ổn định nhất (modularity cao nhất).
- So sánh với Louvain (`python-louvain`) để kiểm tra tính hợp lý.

### 4.3 Bảng output
**`clusters`** (`processed/clusters/`)
| Cột | Kiểu |
| --- | --- |
| `cluster_id` | int |
| `uniprot_id` | string |
| `gene_name` | string |
| `size_cluster` | int |
| `degree` | int |
| `has_disease_gene` | boolean |

**`cluster_stats`**
| Cột | Kiểu |
| --- | --- |
| `cluster_id` | int |
| `size` | int |
| `density` | double |
| `n_disease_genes` | int |
| `disease_ratio` | double |
| `top_go_terms` | string |
| `is_abnormal` | boolean |
| `reason` | string |

### 4.4 Tiêu chí "bất thường" (đề xuất, xác nhận với người phụ trách)
- Cụm có `size >= 10` và `disease_ratio >= 0.3`, hoặc
- Cụm có `density` thấp hơn 10% phân vị toàn đồ thị nhưng chứa >= 3 gene bệnh, hoặc
- Cụm chứa >= 5 gene bệnh thuộc cùng một nhóm bệnh OMIM.

## 5. Các bước triển khai

### Step 1 — Chuẩn bị dữ liệu
- [ ] Load `Data` và `node_index` từ [PPD-15](../PPD-15/plan.md).
- [ ] Tính trọng số cạnh theo công thức ở 4.1, lưu `edge_weight.parquet`.
- [ ] Kiểm tra trọng số trong [0, 1] và không NaN.
- [ ] Chuyển sang `igraph.Graph` (vô hướng, có trọng số).

### Step 2 — Chạy Leiden
- [ ] Cài `leidenalg` và `python-igraph` vào môi trường phân tích.
- [ ] Viết `analysis/leiden.py`, tham số: `resolution`, `seed`, `n_runs`.
- [ ] Chạy nhiều seed, chọn partition có modularity cao nhất.
- [ ] Ghi `resolution`, `seed`, `modularity` vào metadata.
- [ ] Chạy Louvain để so sánh số cụm.

### Step 3 — Thống kê cụm
- [ ] Tính size, density, degree trung bình cho mỗi cụm.
- [ ] Lấy top GO term của cụm từ nhãn thật (không dùng nhãn dự đoán).
- [ ] Lưu `clusters` và `cluster_stats` dạng Parquet.
- [ ] Vẽ biểu đồ phân bố kích thước cụm (lưu PNG trong `docs/`).

### Step 4 — Đối chiếu OMIM/Orphanet
- [ ] Tải danh sách gene bệnh từ OMIM (`mim2gene`) và Orphanet (`en_product4`).
- [ ] Map `gene_name` sang mã bệnh, xử lý gene có nhiều bệnh.
- [ ] Đánh dấu `has_disease_gene` cho từng protein.
- [ ] Tính `disease_ratio` cho từng cụm.

### Step 5 — Xác định cụm bất thường
- [ ] Cài tiêu chí ở 4.4 thành hàm, không hard-code trong notebook.
- [ ] Áp dụng, liệt kê cụm bất thường kèm lý do.
- [ ] Kiểm tra thủ công 5 cụm để xem tiêu chí hợp lý.
- [ ] Ghi rõ tiêu chí đã chọn vào ticket và `docs/clusters.md`.

### Step 6 — Kiểm thử
- [ ] Test trên đồ thị nhỏ có cụm biết trước (2 cụm rõ ràng).
- [ ] Test protein không có gene name không làm lỗi.
- [ ] Test chạy lại với cùng seed cho cùng partition.

## 6. Kiểm thử và kiểm chứng

- Số cụm hợp lý so với kích thước đồ thị.
- Cụm đã biết (ví dụ phức hợp ribosome) xuất hiện với các gene liên quan.
- Kết quả ổn định khi đổi seed nhẹ.
- Danh sách cụm bất thường có lý do rõ ràng cho từng cụm.

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Có `clusters` và `cluster_stats` cho toàn bộ protein.
- [ ] Có danh sách cụm bất thường kèm thống kê và gene bệnh.
- [ ] Tiêu chí "bất thường" được ghi rõ.
- [ ] Có so sánh Leiden và Louvain.
- [ ] Bàn giao mapping protein → cụm cho [PPD-20](../PPD-20/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Đồ thị không liên thông | Nhiều cụm nhỏ, nhiễu | Bỏ cụm size < 3, báo cáo riêng |
| Trọng số embedding sai | Cụm vô nghĩa | Kiểm tra phân bố, thử α khác nhau |
| Map gene bệnh không đầy đủ | Đánh giá thấp | Ghi tỉ lệ map được, dùng cả OMIM và Orphanet |
| Kết quả phụ thuộc seed | Khó tái tạo | Cố định seed, chạy nhiều lần, lưu metadata |

## 9. Câu hỏi mở

- Ngưỡng resolution cho Leiden là bao nhiêu?
- Tiêu chí "bất thường" cần chuyên gia xác nhận?

## 10. Ghi chú nhận bàn giao từ PPD-14

- Dùng `graph.queries.subgraph` hoặc đọc cạnh từ JanusGraph qua Gremlin (`g.E().hasLabel('INTERACTS_WITH')`); `graph.queries` trả cạnh `protein_a`, `protein_b`, `score`. Kết nối: `JANUSGRAPH_URL` mặc định `ws://127.0.0.1:8182/gremlin`, service `docker compose --profile graph up -d janusgraph`. Xem `docs/graph_schema.md`.

## 11. Ghi chú nhận bàn giao từ PPD-15

- Export mới: `python -m graph_build.export --version v1.0-demo100 --namespace MF` (chạy từ gốc repo, dùng `ingestion/.venv`), mất khoảng 14–23 giây. Chạy lại khi PPI, embedding, splits hoặc nhãn đổi; xem `docs/update_graph.md`.
- Đầu ra `graph/exports/{version}/`: `ppi_graph.pt` (`torch_geometric.data.Data`: `x`, `edge_index`, `edge_attr`, `y`, `train_mask`, `val_mask`, `test_mask`), `node_index.parquet` (`uniprot_id`, `node_idx`, `split`, `in_mvp`), `meta.json` (số node/cạnh, `go_terms`, version), `missing_embeddings.txt`.
- Nạp: `torch.load("graph/exports/{version}/ppi_graph.pt", weights_only=False)`.
- Dữ liệu demo: 88 node (protein có embedding trong JanusGraph), 17 cạnh vô hướng (34 cạnh có hướng), 69 node bậc 0, mask 70/10/8, `x` 1536 chiều, `y` 236 GO term MF. Chỉ có embedding cho 88 protein nên đồ thị rất thưa; nêu rõ giới hạn khi báo cáo.
- Với BP/CC: export riêng bằng `--namespace BP` / `--namespace CC` và `--version` tương ứng.
