# PPD-14 — Thiết kế schema và nạp PPI vào JanusGraph

**Epic:** PPD-3 (PPI Graph Fusion) · **Nhãn:** `db`, `graph` · **Trạng thái:** Done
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
- [x] Thêm service `janusgraph` (+ Cassandra nếu chọn) vào `docker-compose.yml`.
  - Kết quả: service `janusgraph` (profile `graph`), image `janusgraph/janusgraph:1.1.0`; không thêm Cassandra.
- [x] Cấu hình volume cho storage, không dùng `tmpfs`.
  - Kết quả: volume `janusgraph_data` gắn vào `/var/lib/janusgraph`.
- [x] Viết script chờ service và kiểm tra kết nối Gremlin.
  - Kết quả: `python -m graph.wait`; kiểm tra cổng TCP rồi chạy truy vấn Gremlin đơn giản.
- [x] Kiểm tra restart container rồi truy vấn lại dữ liệu.
  - Kết quả: sau `docker compose restart janusgraph`, vẫn 15.987 đỉnh / 228.949 cạnh; truy vấn P04637 chạy được.

### Step 2 — Tạo schema
- [x] Viết `graph/schema.groovy` tạo property key, index, label.
- [x] Chạy schema idempotent (kiểm tra tồn tại trước khi tạo).
  - Kết quả: `python -m graph.schema`; chạy 2 lần không đổi, index `byUniprotId` ở trạng thái `ENABLED`.
- [x] Ghi tài liệu schema vào `docs/graph_schema.md`.
- [x] Thêm index cho `uniprot_id` để truy vấn nhanh.
  - Kết quả: composite index unique `byUniprotId`.

### Step 3 — Loader
- [x] Viết `graph/load_ppi.py` dùng Gremlin Python.
- [x] Nạp theo lô, có `--limit` và `--resume-from` để chạy tiếp.
- [x] Đánh dấu `in_mvp = true` cho protein có trong [PPD-7](../PPD-7/plan.md).
  - Kết quả: đọc bảng `residues` của PPD-7; 88/100 protein demo có mặt trong đồ thị PPI.
- [x] Log số cạnh bỏ qua do trùng hoặc self-loop.
  - Kết quả: nguồn có 0 self-loop, 0 cặp trùng; log cũng đếm cạnh đã có khi nạp lại.

### Step 4 — Truy vấn lân cận
- [x] Viết `neighbors_1(uid, limit)` trả về danh sách `uniprot_id`, `score`.
  - Kết quả: `graph/queries.py`, trả thêm `gene_name`; protein lạ trả `[]`.
- [x] Viết `neighbors_2(uid, limit)` trả về lân cận bậc 2, loại trùng.
  - Kết quả: chỉ protein ở đúng khoảng cách 2, bỏ protein gốc và lân cận trực tiếp; `score` là điểm cạnh cao nhất ở bước cuối.
- [x] Viết `subgraph(uids, hops)` trả về node và cạnh cho export.
  - Kết quả: đồ thị con cảm sinh; `uids=None` trả toàn bộ đồ thị cho PPD-15.
- [x] Đo thời gian truy vấn trên 10 protein bậc cao.
  - Kết quả: `neighbors_1(limit=20)` trung bình 71,9 ms (gồm lần gọi đầu 554 ms); `neighbors_2(limit=20)` trung bình 1,30 giây, chậm nhất 1,99 giây (P04637).

### Step 5 — Kiểm tra dữ liệu
- [x] So sánh số đỉnh với số UniProt ID duy nhất trong nguồn.
  - Kết quả: 15.987 = 15.987.
- [x] So sánh số cạnh với số cạnh sau khi lọc score.
  - Kết quả: 228.949 = 228.949.
- [x] Nạp lại hai lần: số đỉnh và số cạnh không đổi.
  - Kết quả: lần 2 mất 16,6 giây, tạo 0 đỉnh, 0 cạnh, bỏ qua 228.949 cạnh đã có; số đỉnh/cạnh giữ nguyên.
- [x] Kiểm tra dữ liệu còn sau restart.
  - Kết quả: đạt.

### Step 6 — Kiểm thử
- [x] Test truy vấn với protein không tồn tại: trả rỗng, không lỗi.
- [x] Test `neighbors_2` không trả về chính protein gốc.
- [x] Test `subgraph` với 2 protein có cạnh chung.
  - Kết quả: `processing/tests/test_graph_ppi.py` có 10 test, cả 10 pass với JanusGraph thật; test tự bỏ qua nếu server không chạy.

## 6. Kiểm thử và kiểm chứng

- Số node và cạnh khớp file nguồn sau khi nạp.
- Truy vấn lân cận chạy dưới vài giây cho một protein.
- Nạp lại không tạo cạnh trùng.
- Dữ liệu còn sau khi restart container.

## 7. Định nghĩa hoàn thành (DoD)

- [x] Schema rõ ràng, có tài liệu.
- [x] Nạp đủ PPI, số node/cạnh khớp nguồn.
- [x] Truy vấn lân cận bậc 1 và bậc 2 hoạt động.
- [x] Nạp lại idempotent, dữ liệu bền sau restart.
- [x] Bàn giao hàm truy vấn cho [PPD-15](../PPD-15/plan.md), [PPD-17](../PPD-17/plan.md), [PPD-20](../PPD-20/plan.md).
  - Ghi chú: dùng `from graph.queries import neighbors_1, neighbors_2, subgraph`; xem `docs/graph_schema.md`.

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| JanusGraph ngốn RAM | Máy treo | Dùng BerkeleyDB, giới hạn heap, ghi quyết định |
| Nạp chậm | Mất thời gian | Nạp theo lô, index đúng, tránh truy vấn từng cạnh |
| Tạo đỉnh trùng | Đồ thị sai | Dùng `coalesce`, kiểm tra unique index |
| Mất dữ liệu khi restart | Phải nạp lại | Volume cố định, test restart |

## 9. Câu hỏi mở

- Chọn Cassandra hay BerkeleyDB cho MVP?
  - Chọn **BerkeleyDB JE + Lucene** nhúng trong container JanusGraph vì máy chỉ có khoảng 4 GB RAM. Heap 768 MB, `mem_limit: 1g`, volume `janusgraph_data`.
- Có giữ toàn bộ mạng STRING hay chỉ protein trong tập MVP?
  - Giữ **toàn bộ** mạng STRING (`ppi_edges`, 15.987 protein, 228.949 cạnh). Protein thuộc PPD-7 được đánh dấu `in_mvp = true` (88 protein) để lọc khi cần.

## 10. Kết quả thực hiện (PPD-14)

- Code: `graph/__init__.py`, `graph/client.py`, `graph/schema.groovy`, `graph/schema.py`, `graph/load_ppi.py`, `graph/queries.py`, `graph/wait.py`.
- Hạ tầng: service `janusgraph` trong `docker-compose.yml` (profile `graph`), volume `janusgraph_data`, `config/janusgraph.properties` (file mẫu), tài liệu `docs/graph_schema.md`.
- Thêm `gremlinpython==3.7.3` vào `processing/requirements.txt`.
- Backend: BerkeleyDB JE + Lucene, image `janusgraph/janusgraph:1.1.0`, heap `-Xms256m -Xmx768m`, container giới hạn 1 GiB, dữ liệu ở volume. `gremlinserver.maxContentLength=4194304`, `evaluationTimeout=180000` để gửi lô 10.000 cạnh.
- Schema: vertex `Protein` (`uniprot_id`, `gene_name`, `in_mvp`), edge `INTERACTS_WITH` (`score`), composite index unique `byUniprotId` (`ENABLED`). `python -m graph.schema` chạy lại an toàn.
- Nạp lần đầu: 228.949 cạnh nguồn, 0 self-loop, 0 trùng; 23 lô 10.000 cạnh; tạo 15.987 đỉnh, 228.949 cạnh trong **107,3 giây**. Đỉnh/cạnh khớp nguồn. 218 protein trong PPI không có trong bảng `proteins` nhận `gene_name=""`; 88 protein có `in_mvp=true`.
- Nạp lại: **16,6 giây**, 0 đỉnh/cạnh mới, bỏ qua 228.949 cạnh đã có; số đỉnh/cạnh không đổi.
- Restart: `docker compose restart janusgraph` giữ nguyên 15.987 đỉnh / 228.949 cạnh; `neighbors_1("P04637", 3)` trả BRCA1, HDAC1, UBE3A (score 999).
- Truy vấn trên 10 protein bậc cao (P04637, P62979, P00533, P62987, P35222, P31749, P62805, Q71DI3, P60709, P35544):
  - `neighbors_1(limit=20)`: trung bình 71,9 ms, chậm nhất 554 ms ở lần gọi đầu (các lần sau 15–23 ms).
  - `neighbors_2(limit=20)`: trung bình 1,30 giây, chậm nhất 1,99 giây.
- Test: `processing/tests/test_graph_ppi.py` 10 test pass (`cd processing && ../ingestion/.venv/Scripts/python.exe -m pytest tests/test_graph_ppi.py -q`). Gồm loader (chuẩn hóa, bỏ self-loop/trùng, nạp lại idempotent, `--limit`, `--resume-from`) và truy vấn (protein lạ trả rỗng, `neighbors_2` bỏ gốc/lân cận trực tiếp, `subgraph` 2 seed).
- Lưu ý: lần nạp đầu dùng nhiều CPU local và container gần chạm giới hạn 1 GiB; truy vấn bình thường ổn định.
- Ghi chú: `neighbors_2` gom điểm theo đích ở phía server rồi lọc lân cận trực tiếp ở Python (nhanh hơn khoảng 3 lần so với lọc `P.without` trực tiếp trên đồ thị).

## 11. Ghi chú sau review PR #20

- `graph/queries.py`: `neighbors_1` sắp thêm theo `uniprot_id` khi cùng `score` để kết quả ổn định; `subgraph(None)` đọc thẳng toàn bộ node/cạnh (`g.V()`, `g.E()`) thay vì `P.within` với 15.987 ID; gom phần tạo danh sách cạnh vào `_rows_to_edges`.
- `graph/load_ppi.py`: bỏ fallback chạy trực tiếp file và 2 hằng số không dùng; gọn phần tạo `vmeta`; kiểm tra cạnh đã tồn tại theo cả hai chiều (`Direction.BOTH`) để không thêm cạnh trùng nếu cạnh cũ nằm ngược chiều. Ghi rõ: cạnh đã có được bỏ qua, không cập nhật `score`.
- `graph/client.py`: gom import Gremlin lên đầu file, bỏ biến `DEFAULT_URL` đọc biến môi trường lúc import (chỉ đọc trong `server_url()`). `graph/schema.py`: gom import `argparse` lên đầu file, bỏ dòng trống thừa.
- Test: thêm kiểm tra `subgraph` với `hops=0`; kiểm tra kỹ `--limit` / `--resume-from` (nạp từng phần, đúng cạnh nào đã vào đồ thị); thêm ca cạnh cũ ngược chiều B→A thì loader bỏ qua cạnh A–B và không đổi `score`; bỏ tham số `loaded` không dùng ở test rỗng. `tests/test_graph_ppi.py`: 11 passed.
- Kiểm tra lại: `python -m graph.schema` chạy lại vẫn `ENABLED`; `python -m graph.load_ppi --limit 0 --json` trả 0 cạnh tạo mới, giữ 15.987 đỉnh / 228.949 cạnh; `subgraph(None)` trả đúng 15.987 node / 228.949 cạnh trong 17,9 giây, 88 node `in_mvp`.
