# JanusGraph PPI schema (PPD-14)

Nạp mạng PPI human từ STRING (`combined_score >= 700`) vào JanusGraph và cung cấp hàm truy vấn lân cận cho PPD-15, PPD-17, PPD-20.

## Chọn backend: BerkeleyDB thay cho Cassandra

Máy chạy demo chỉ có khoảng 4 GB RAM (Docker thấy 3,76 GiB). Cassandra tốn thêm khoảng 1–2 GB RAM nên không dùng được. Phương án dự phòng trong plan được chọn:

- Image `janusgraph/janusgraph:1.1.0`, một container duy nhất.
- Storage backend `berkeleyje`, index `lucene`, nhúng trong container.
- Heap JVM: `-Xms256m -Xmx768m` qua biến `JAVA_OPTIONS` trong `docker-compose.yml`.
- Giới hạn container: `mem_limit: 1g`.
- Volume `janusgraph_data` gắn vào `/var/lib/janusgraph` nên dữ liệu còn sau khi restart.

File mẫu `config/janusgraph.properties` ghi lại các tham số chính. Service lấy cùng giá trị qua biến môi trường `janusgraph.*` vì entrypoint của image tạo lại file cấu hình mỗi lần khởi động.

## Schema

Định nghĩa trong `graph/schema.groovy`, chạy idempotent bằng `python -m graph.schema`.

| Thành phần | Kiểu | Ghi chú |
| --- | --- | --- |
| Vertex label `Protein` | — | một đỉnh cho mỗi UniProt ID |
| `uniprot_id` | String | property key, có index unique |
| `gene_name` | String | từ bảng `proteins` của PPD-6; chuỗi rỗng nếu không có |
| `in_mvp` | Boolean | true nếu protein có cấu trúc trong PPD-7 (bảng `residues`) |
| Edge label `INTERACTS_WITH` | — | cạnh vô hướng khi truy vấn (`bothE`/`both`), lưu một chiều |
| `score` | Integer | `combined_score` STRING (700–999) |
| Index `byUniprotId` | composite, unique | trên `Protein.uniprot_id`, trạng thái `ENABLED` |

Quy tắc khi nạp:

- Cặp protein được chuẩn hóa `protein_a < protein_b`.
- Bỏ self-loop và cặp trùng (nếu có); cặp trùng giữ score lớn nhất và được đếm trong log.
- Mỗi cặp chỉ có một cạnh; nạp lại kiểm tra cạnh đã tồn tại (cả hai chiều) nên không tạo trùng. Cạnh đã có được bỏ qua, không cập nhật `score`.
- `gene_name` lấy từ PPD-6; 218 protein trong PPI không có trong bảng `proteins` nhận `gene_name = ""` và `in_mvp = false`. Thuộc tính đỉnh được ghi khi tạo đỉnh mới.

## Chạy

Khởi động JanusGraph và chờ sẵn sàng:

```bash
docker compose --profile graph up -d janusgraph
python -m graph.wait --timeout 120
```

Tạo schema (chạy lại an toàn):

```bash
python -m graph.schema
```

Nạp PPI (mặc định đọc `ingestion/data/interim/ppi_edges`):

```bash
python -m graph.load_ppi                              # nạp toàn bộ
python -m graph.load_ppi --limit 100                 # thử nhanh
python -m graph.load_ppi --resume-from 100000 --limit 50000
```

Tùy chọn: `--url`, `--edges`, `--proteins`, `--mvp`, `--batch-size` (mặc định 10.000), `--limit`, `--resume-from`, `--json`.
`--resume-from N` bỏ qua N cạnh sạch đầu tiên (sau khi sắp xếp theo `(protein_a, protein_b)`); `--limit N` nạp tối đa N cạnh.

Mỗi lô 10.000 cạnh được gửi dưới dạng Gremlin bindings (không nhúng vào script) để script Groovy nhỏ và nhanh. Vì vậy `docker-compose.yml` đặt `gremlinserver.maxContentLength: 4194304` và `gremlinserver.evaluationTimeout: 180000`.

## Dùng như thư viện

```python
from graph.queries import neighbors_1, neighbors_2, subgraph

rows = neighbors_1("P04637", limit=20)      # [{"uniprot_id", "gene_name", "score"}]
rows2 = neighbors_2("P04637", limit=20)     # bậc 2, bỏ chính protein gốc
sub = subgraph(["P04637", "P38398"], hops=1)  # {"nodes": [...], "edges": [...]}
```

- `neighbors_1(uid, limit)`: lân cận bậc 1, sắp theo `score` giảm dần. Protein không tồn tại trả `[]`, không báo lỗi.
- `neighbors_2(uid, limit)`: protein ở đúng khoảng cách 2, loại protein gốc và các protein nối trực tiếp; mỗi protein một dòng, `score` là điểm cạnh cao nhất ở bước cuối. Sắp theo `score` giảm dần rồi `uniprot_id`.
- `subgraph(uids, hops)`: đồ thị con cảm sinh quanh các protein seed (tối đa `hops` bước); trả node (`uniprot_id`, `gene_name`, `in_mvp`) và cạnh (`protein_a`, `protein_b`, `score`, với `protein_a < protein_b`). `uids=None` trả toàn bộ đồ thị để PPD-15 export (đo được 15.987 node / 228.949 cạnh trong 17,9 giây). Node/cạnh được sắp xếp cố định.
- `count_proteins()`, `count_edges()`: đếm nhanh số đỉnh/cạnh.

## Kết quả trên dữ liệu thật

| Mục | Kết quả |
| --- | --- |
| Protein nguồn (UniProt ID duy nhất trong `ppi_edges`) | 15.987 |
| Cạnh nguồn (`combined_score >= 700`) | 228.949 |
| Đỉnh/cạnh sau nạp | 15.987 / 228.949 (khớp nguồn) |
| Self-loop / cặp trùng trong nguồn | 0 / 0 |
| Protein `in_mvp = true` | 88 (trong 100 protein demo PPD-7) |
| Số lô | 23 (10.000 cạnh/lô, lô cuối 8.949) |
| Thời gian nạp lần đầu | 107,3 giây |
| Nạp lại lần 2 | 16,6 giây, 0 đỉnh mới, 0 cạnh mới, bỏ qua 228.949 cạnh đã có |
| Sau `docker compose restart janusgraph` | vẫn 15.987 đỉnh / 228.949 cạnh; truy vấn P04637 trả BRCA1, HDAC1, UBE3A (score 999) |
| `neighbors_1(limit=20)` trên 10 protein bậc cao | trung bình 71,9 ms (lần gọi đầu 554 ms làm ấm cache; 9 lần sau 15–23 ms) |
| `neighbors_2(limit=20)` trên 10 protein bậc cao | trung bình 1,30 giây, chậm nhất 1,99 giây (P04637) |

Dung lượng container sau nạp khoảng 1 GiB (đỉnh giới hạn), CPU lúc nạp dùng nhiều lõi local.

## Kiểm thử

`processing/tests/test_graph_ppi.py` có 10 test, chạy với JanusGraph thật qua Gremlin (`JANUSGRAPH_URL`, mặc định `ws://127.0.0.1:8182/gremlin`). Nếu server không chạy, test được bỏ qua.

```bash
cd processing
../ingestion/.venv/Scripts/python.exe -m pytest tests/test_graph_ppi.py -q
```

Các ca chính: chuẩn hóa cặp và bỏ self-loop/trùng; nạp đúng số đỉnh/cạnh; nạp lại idempotent; `neighbors_1` sắp xếp và giới hạn; protein không tồn tại trả rỗng; `neighbors_2` không trả protein gốc hay lân cận bậc 1; `subgraph` với 2 seed có cạnh chung; `--limit` và `--resume-from`. Test dùng ID tạm tiền tố `ZZPPD14_` và xóa sạch sau khi chạy.
