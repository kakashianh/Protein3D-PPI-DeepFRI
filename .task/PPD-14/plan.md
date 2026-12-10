# PPD-14 — Thiết kế schema và nạp PPI vào JanusGraph

**Epic:** PPD-3 (PPI Graph Fusion) · **Nhãn:** `db`, `graph` · **Trạng thái:** To Do
**Phụ thuộc:** [PPD-6](../PPD-6/plan.md)
**Bàn giao cho:** [PPD-15](../PPD-15/plan.md), [PPD-17](../PPD-17/plan.md), [PPD-20](../PPD-20/plan.md)

## 1. Mục tiêu

Nạp mạng PPI human (STRING, `combined_score >= 700`) vào JanusGraph. Thiết kế schema đỉnh `Protein` và cạnh `INTERACTS_WITH`. Viết sẵn truy vấn lân cận bậc 1 và bậc 2 để dùng cho export và API.

## 2. Phạm vi

### Trong phạm vi
- Schema: đỉnh `Protein` (UniProt ID), cạnh `INTERACTS_WITH` (score STRING).
- Nạp idempotent từ bảng `ppi_edges`.
- Truy vấn lân cận bậc 1, bậc 2.
- Kiểm tra số node/cạnh khớp nguồn, kiểm tra dữ liệu còn sau restart.

### Ngoài phạm vi
- Export sang PyTorch Geometric → [PPD-15](../PPD-15/plan.md).
- Chạy Leiden trên đồ thị → [PPD-17](../PPD-17/plan.md).
- Crawl dữ liệu STRING → [PPD-6](../PPD-6/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-6](../PPD-6/plan.md) | Đi trước | `ppi_edges` trong `processed/` hoặc `interim/` |
| [PPD-7](../PPD-7/plan.md) | Tham chiếu | Chỉ nạp protein có trong tập MVP (nếu cần thu gọn) |
| [PPD-15](../PPD-15/plan.md) | Đi sau | Truy vấn subgraph, đọc số node/cạnh |
| [PPD-17](../PPD-17/plan.md) | Đi sau | Truy vấn đồ thị có trọng số để chạy Leiden |
| [PPD-20](../PPD-20/plan.md) | Đi sau | Truy vấn lân cận bậc 1/2 cho endpoint |
| [PPD-12](../PPD-12/plan.md) | Song song | Trọng số tương đồng có thể lấy từ Milvus cho Leiden |

## 4. Thiết kế

### 4.1 Schema
- **Đỉnh** `Protein`
  - `uniprot_id` (String, index unique, composite index)
  - `gene_name` (String)
  - `in_mvp` (Boolean) — đánh dấu protein thuộc tập có cấu trúc
- **Cạnh** `INTERACTS_WITH`
  - `score` (Integer, 0–1000)
  - Chỉ một cạnh cho mỗi cặp protein, không self-loop.

### 4.2 Backend
- Ưu tiên Cassandra trong Docker volume.
- Nếu máy thiếu RAM, dùng BerkeleyDB embedded. Ghi quyết định và lý do vào ticket.
- Cấu hình heap và cache trong `config/janusgraph.properties`, commit file mẫu (không chứa secret).

### 4.3 Quy tắc nạp
- Đọc `ppi_edges` theo lô 10.000 cạnh.
- `g.V().has('uniprot_id', uid).fold().coalesce(unfold(), addV('Protein')...)` để không tạo trùng đỉnh.
- Kiểm tra cạnh đã tồn tại trước khi thêm, hoặc dùng khóa duy nhất trên cặp.
- Commit theo lô, log số đỉnh/cạnh sau mỗi lô.

## 5. Các bước triển khai

### Step 1 — Dựng JanusGraph
- [ ] Thêm service `janusgraph` (+ Cassandra nếu chọn) vào `docker-compose.yml`.
- [ ] Cấu hình volume cho storage, không dùng `tmpfs`.
- [ ] Viết script chờ service và kiểm tra kết nối Gremlin.
- [ ] Kiểm tra restart container rồi truy vấn lại dữ liệu.

### Step 2 — Tạo schema
- [ ] Viết `graph/schema.groovy` tạo property key, index, label.
- [ ] Chạy schema idempotent (kiểm tra tồn tại trước khi tạo).
- [ ] Ghi tài liệu schema vào `docs/graph_schema.md`.
- [ ] Thêm index cho `uniprot_id` để truy vấn nhanh.

### Step 3 — Loader
- [ ] Viết `graph/load_ppi.py` dùng Gremlin Python.
- [ ] Nạp theo lô, có `--limit` và `--resume-from` để chạy tiếp.
- [ ] Đánh dấu `in_mvp = true` cho protein có trong [PPD-7](../PPD-7/plan.md).
- [ ] Log số cạnh bỏ qua do trùng hoặc self-loop.

### Step 4 — Truy vấn lân cận
- [ ] Viết `neighbors_1(uid, limit)` trả về danh sách `uniprot_id`, `score`.
- [ ] Viết `neighbors_2(uid, limit)` trả về lân cận bậc 2, loại trùng.
- [ ] Viết `subgraph(uids, hops)` trả về node và cạnh cho export.
- [ ] Đo thời gian truy vấn trên 10 protein bậc cao.

### Step 5 — Kiểm tra dữ liệu
- [ ] So sánh số đỉnh với số UniProt ID duy nhất trong nguồn.
- [ ] So sánh số cạnh với số cạnh sau khi lọc score.
- [ ] Nạp lại hai lần: số đỉnh và số cạnh không đổi.
- [ ] Kiểm tra dữ liệu còn sau restart.

### Step 6 — Kiểm thử
- [ ] Test truy vấn với protein không tồn tại: trả rỗng, không lỗi.
- [ ] Test `neighbors_2` không trả về chính protein gốc.
- [ ] Test `subgraph` với 2 protein có cạnh chung.

## 6. Kiểm thử và kiểm chứng

- Số node và cạnh khớp file nguồn sau khi nạp.
- Truy vấn lân cận chạy dưới vài giây cho một protein.
- Nạp lại không tạo cạnh trùng.
- Dữ liệu còn sau khi restart container.

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Schema rõ ràng, có tài liệu.
- [ ] Nạp đủ PPI, số node/cạnh khớp nguồn.
- [ ] Truy vấn lân cận bậc 1 và bậc 2 hoạt động.
- [ ] Nạp lại idempotent, dữ liệu bền sau restart.
- [ ] Bàn giao hàm truy vấn cho [PPD-15](../PPD-15/plan.md), [PPD-17](../PPD-17/plan.md), [PPD-20](../PPD-20/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| JanusGraph ngốn RAM | Máy treo | Dùng BerkeleyDB, giới hạn heap, ghi quyết định |
| Nạp chậm | Mất thời gian | Nạp theo lô, index đúng, tránh truy vấn từng cạnh |
| Tạo đỉnh trùng | Đồ thị sai | Dùng `coalesce`, kiểm tra unique index |
| Mất dữ liệu khi restart | Phải nạp lại | Volume cố định, test restart |

## 9. Câu hỏi mở

- Chọn Cassandra hay BerkeleyDB cho MVP?
- Có giữ toàn bộ mạng STRING hay chỉ protein trong tập MVP?
