# PPD-17 — Phát hiện cụm protein (Leiden) và đối chiếu OMIM/Orphanet

**Epic:** PPD-3 (PPI Graph Fusion) · **Nhãn:** `analysis`, `graph` · **Trạng thái:** Done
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
- [x] Load `Data` và `node_index` từ [PPD-15](../PPD-15/plan.md).
- [x] Tính trọng số cạnh theo công thức ở 4.1, lưu `edge_weight.parquet`.
- [x] Kiểm tra trọng số trong [0, 1] và không NaN.
- [x] Chuyển sang `igraph.Graph` (vô hướng, có trọng số).

### Step 2 — Chạy Leiden
- [x] Cài `leidenalg` và `python-igraph` vào môi trường phân tích.
- [x] Viết `analysis/leiden.py`, tham số: `resolution`, `seed`, `n_runs`.
- [x] Chạy nhiều seed, chọn partition có modularity cao nhất.
- [x] Ghi `resolution`, `seed`, `modularity` vào metadata.
- [x] Chạy Louvain để so sánh số cụm.

### Step 3 — Thống kê cụm
- [x] Tính size, density, degree trung bình cho mỗi cụm.
- [x] Lấy top GO term của cụm từ nhãn thật (không dùng nhãn dự đoán).
- [x] Lưu `clusters` và `cluster_stats` dạng Parquet.
- [x] Vẽ biểu đồ phân bố kích thước cụm (lưu PNG trong `docs/`).

### Step 4 — Đối chiếu OMIM/Orphanet
- [x] Tải danh sách gene bệnh từ OMIM (`mim2gene`) và Orphanet (`en_product4`).
- [x] Map `gene_name` sang mã bệnh, xử lý gene có nhiều bệnh.
- [x] Đánh dấu `has_disease_gene` cho từng protein.
- [x] Tính `disease_ratio` cho từng cụm.

### Step 5 — Xác định cụm bất thường
- [x] Cài tiêu chí ở 4.4 thành hàm, không hard-code trong notebook.
- [x] Áp dụng, liệt kê cụm bất thường kèm lý do.
- [x] Kiểm tra thủ công 5 cụm để xem tiêu chí hợp lý.
- [x] Ghi rõ tiêu chí đã chọn vào ticket và `docs/clusters.md`.

### Step 6 — Kiểm thử
- [x] Test trên đồ thị nhỏ có cụm biết trước (2 cụm rõ ràng).
- [x] Test protein không có gene name không làm lỗi.
- [x] Test chạy lại với cùng seed cho cùng partition.

## 6. Kiểm thử và kiểm chứng

- Số cụm hợp lý so với kích thước đồ thị.
- Cụm đã biết (ví dụ phức hợp ribosome) xuất hiện với các gene liên quan.
- Kết quả ổn định khi đổi seed nhẹ.
- Danh sách cụm bất thường có lý do rõ ràng cho từng cụm.

## 7. Định nghĩa hoàn thành (DoD)

- [x] Có `clusters` và `cluster_stats` cho toàn bộ protein.
- [x] Có danh sách cụm bất thường kèm thống kê và gene bệnh.
- [x] Tiêu chí "bất thường" được ghi rõ.
- [x] Có so sánh Leiden và Louvain.
- [x] Bàn giao mapping protein → cụm cho [PPD-20](../PPD-20/plan.md).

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


## 12. Kết quả và bàn giao

- Code: `analysis/` (`leiden.py`, `disease.py`, `cli.py`, `config.yaml`, `README.md`), test `processing/tests/test_leiden.py` (**9 passed**). Chạy: `ingestion/.venv/Scripts/python.exe -m analysis` (12,3 giây).
- Trọng số: `weight = alpha * ((cosine + 1) / 2) + (1 - alpha) * score_norm`, `alpha = 0.5`; `edge_weight.parquet` có 17 cạnh, weight trong `[0.4250, 0.9983]`, không NaN.
- Leiden (`RBConfigurationVertexPartition`, `resolution=1.0`, `seed=0`, `n_runs=10`, `n_iterations=-1`): 75 cụm (6 cụm không đơn lẻ + 69 cụm đơn lẻ do 69 node bậc 0), modularity `0.579585`; cả 10 seed cho cùng partition (`unique_partitions=1`). 72 cụm nhỏ (`size < 3`) báo cáo riêng, không đánh dấu bất thường.
- Louvain (`community_louvain`, cùng trọng số, resolution=1.0): 75 cụm, modularity `0.579585`. Thử `alpha = 0, 0.5, 1`: Leiden và Louvain đều cho cùng partition (bảng `results/leiden_comparison.csv`, `.md`).
- Gene bệnh: Orphanet `en_product6.xml` (4.271 bệnh, 4.648 gene, 8.547 liên kết) + `mim2gene.txt`; 26/88 protein demo là gene bệnh, 0 protein thiếu gene name. Ghi chú: `en_product4.xml` là phenotype HPO (không có cặp gene-bệnh) nên dùng `en_product6.xml`; `mim2gene` chỉ là mapping gene → MIM entry, không phải phenotype; tiêu chí 3 dùng mã bệnh chung từ Orphanet.
- Tiêu chí bất thường: (1) `size >= 10` và `disease_ratio >= 0.3`; (2) `size >= 2`, `density < p10` của cụm `size >= 2`, `n_disease_genes >= 3`; (3) `>= 5` gene bệnh cùng một mã bệnh. Kết quả demo: 1 cụm bất thường là cụm 0 (TP53, CDK9, TFAM, CASP8, RTF1, BAG5): `size=6`, `density=0.3333 < p10=0.5000`, 3 gene bệnh (TP53, CASP8, BAG5), thỏa tiêu chí 2. Đã kiểm tra thủ công 6 cụm không đơn lẻ (xem `docs/clusters.md`).
- Đầu ra: `ingestion/data/processed/clusters/{clusters,cluster_stats,edge_weight}.parquet`, `abnormal_clusters.csv`, `metadata.json`; `results/leiden_comparison.csv/.md`; `docs/clusters.md`, `docs/cluster_size_distribution.png`.
- Giới hạn: đồ thị demo chỉ 88/100 protein, 17 cạnh, 69 node bậc 0 nên 69 cụm đơn lẻ không có ý nghĩa sinh học; chưa kiểm tra được ảnh hưởng của alpha trên đồ thị dày.

## 14. Review PR #23

- `analysis/leiden.py`:
  - `load_export` kiểm tra thêm `embedding_dim` hợp lệ, `edge_attr` phải có shape `[E, 1]`, hữu hạn và trong `[0, 1]`.
  - `load_positive_labels(labels_path, namespace=...)`: lọc nhãn theo `namespace` của export (và bỏ `is_negative`) để `top_go_terms` không trộn MF/BP/CC; pipeline truyền `namespace` vào. Kết quả cụm không đổi; `top_go_terms` của cụm 0 đổi thành term MF: `GO:0005515 (6); GO:0003682 (3); GO:0031625 (3)`.
  - `compute_edge_weights`: kiểm tra `node_idx` phải `0..N-1` đúng thứ tự.
  - Thêm `_validate_weighted_graph` cho `leiden_clusters` và `louvain_clusters`: đồ thị vô hướng, có trọng số, trọng số hữu hạn trong `[0, 1]`.
  - `write_abnormal_csv`: protein thiếu gene name ghi uniprot_id thay vì chuỗi rỗng; bỏ biến `meta` không dùng trong `run_pipeline`.
- `analysis/README.md`, `docs/clusters.md`: ghi rõ `top_go_terms` lọc theo namespace; map gene bệnh khớp gene symbol chính xác, không dùng alias.
- `processing/tests/test_leiden.py`: sửa XML fixture đúng cấu trúc Orphanet (`Disorder` cùng cấp trong `DisorderList`); thêm test lọc namespace/nhãn âm cho `load_positive_labels`, test `compute_edge_weights` bắt edge_attr lệch hai chiều/ngoài `[0, 1]`/trùng cạnh có hướng/`node_idx` sai, test `build_graph` bắt cạnh trùng và node lạ, test kiểm tra trọng số trong Leiden/Louvain. **13 passed**.
- Chạy lại `python -m analysis`: Leiden/Louvain vẫn 75 cụm, modularity `0.579585`, 1 cụm bất thường (cụm 0); `results/leiden_comparison.csv/.md` không đổi.
