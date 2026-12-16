# PPD-12 — Lưu embedding cấu trúc vào Milvus và truy vấn ANN

**Epic:** PPD-2 (DeepFRI Structure Encoder) · **Nhãn:** `model`, `vector-db` · **Trạng thái:** Xong trên tập demo 100 protein
**Phụ thuộc:** [PPD-11](../PPD-11/plan.md)
**Bàn giao cho:** [PPD-20](../PPD-20/plan.md), [PPD-17](../PPD-17/plan.md), [PPD-19](../PPD-19/plan.md)

## 1. Mục tiêu

Lưu embedding protein vào Milvus để truy vấn láng giềng gần nhất (ANN). Mỗi bản ghi có metadata: UniProt ID, nguồn cấu trúc, nhãn GO dự đoán. Truy vấn top-k phải trả về protein có chức năng liên quan.

## 2. Phạm vi

### Trong phạm vi
- Collection Milvus với index HNSW hoặc IVF, metric cosine.
- Script upsert idempotent.
- Hàm truy vấn top-k theo vector hoặc theo UniProt ID.
- Kiểm tra thủ công chất lượng truy vấn trên vài trường hợp.

### Ngoài phạm vi
- Sinh embedding → [PPD-11](../PPD-11/plan.md).
- API HTTP → [PPD-20](../PPD-20/plan.md).
- Truy vấn theo đồ thị PPI → [PPD-14](../PPD-14/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-11](../PPD-11/plan.md) | Đi trước | Bảng `embeddings` và `go_predictions` |
| [PPD-6](../PPD-6/plan.md) | Đi trước | Tên gene, tên protein để hiển thị trong kết quả |
| [PPD-20](../PPD-20/plan.md) | Đi sau | Gọi hàm truy vấn top-k khi có request |
| [PPD-17](../PPD-17/plan.md) | Tham chiếu | Trọng số cạnh Leiden có thể dùng độ tương đồng embedding |
| [PPD-19](../PPD-19/plan.md) | Đi sau | Cấu hình "node2vec-only" cần đồ thị và vector để so sánh |

## 4. Thiết kế

### 4.1 Collection `protein_embeddings`
| Trường | Kiểu | Ghi chú |
| --- | --- | --- |
| `id` | VARCHAR(32), primary | `<uniprot_id>:<namespace>` (xem ghi chú dưới) |
| `uniprot_id` | VARCHAR(16) | |
| `namespace` | VARCHAR(4) | `MF` / `BP` / `CC` |
| `embedding` | FLOAT_VECTOR(1536) | Chiều lấy từ [PPD-11](../PPD-11/plan.md) |
| `gene_name` | VARCHAR(64) | |
| `structure_source` | VARCHAR(16) | `pdb` / `alphafold` |
| `go_predicted` | VARCHAR(1024) | Danh sách `go_id:score` nối bằng dấu phẩy |
| `namespace_top` | VARCHAR(16) | Namespace của nhãn điểm cao nhất |
| `inference_version` | VARCHAR(64) | |
| `updated_at` | INT64 | Unix timestamp |

Ghi chú thiết kế:
- **Chiều vector là 1536**, không phải 1024. Đây là chiều thật của embedding PPD-11 (3 model, mỗi protein 3 vector 1536 chiều).
- **Khóa chính là `id`, không phải `uniprot_id`.** PPD-11 sinh 3 embedding cho mỗi protein (MF, BP, CC) và chúng ở 3 không gian khác nhau (đã đo: chênh tới 0.53 giữa các model), nên không gộp thành một bản ghi được. 100 protein → 300 bản ghi.
- `go_predicted` và `namespace_top` tính trên toàn bộ `go_predictions` của protein (cả 3 namespace), giống nhau cho 3 bản ghi của cùng protein.

### 4.2 Index
- `index_type`: HNSW, `metric_type`: COSINE, `M=16`, `efConstruction=200`.
- Tham số tìm kiếm mặc định: `ef=64`.
- Tham số ghi trong `processing/vector_db/config.yaml` để so sánh sau.

### 4.3 Quy tắc upsert
- Khóa chính `id`, upsert theo lô 500 bản ghi.
- Chỉ upsert bản ghi có `inference_version` khác bản ghi hiện có.
- Chuẩn hóa vector L2 trước khi insert để cosine ổn định.

### 4.4 Vector store
- Dùng **Milvus Lite** (`milvus-lite` + `pymilvus`), chạy trong tiến trình Python, lưu ở `ingestion/data/processed/vector_db/milvus_lite.db/`. Lý do: máy chỉ có 3,76 GB RAM, Milvus standalone cần thêm etcd và MinIO, khoảng 2 GB. Chỉ có 300 vector nên Milvus Lite là đủ.
- Không thêm service vào `docker-compose.yml`; khi lên dữ liệu thật mới chuyển sang Milvus server, giữ nguyên schema và hàm truy vấn.

## 5. Các bước triển khai

### Step 1 — Vector store (thay cho dựng Milvus standalone)
- [x] Dùng Milvus Lite thay cho service `milvus` + `minio` trong `docker-compose.yml`.
- [x] Dữ liệu nằm trong thư mục cố định `ingestion/data/processed/vector_db/milvus_lite.db/` (không cần `scripts/wait_for_milvus.py`).
- [x] Kiểm tra dữ liệu còn lại sau khi mở lại tiến trình khác (`test_reopened_store_can_search`, và lần chạy upsert thứ hai đọc được 300 bản ghi).

### Step 2 — Tạo schema và index
- [x] `processing/vector_db/schema.py` định nghĩa collection và index idempotent.
- [x] `ensure_collection()` tạo nếu chưa có, không xóa dữ liệu cũ.
- [x] Kiểm tra chiều vector khớp cấu hình, báo lỗi rõ nếu lệch.

### Step 3 — Script upsert
- [x] Đọc `embeddings` và `go_predictions` từ volume (output PPD-11).
- [x] Join thêm `gene_name` từ bảng `proteins` của [PPD-6](../PPD-6/plan.md).
- [x] Upsert theo lô, log số bản ghi thêm mới và cập nhật.
- [x] Chạy lại hai lần: số bản ghi không tăng, dữ liệu không đổi.

### Step 4 — Truy vấn ANN
- [x] `search_by_vector(vec, k, namespace=None)` trả về `uniprot_id`, `score`, `gene_name`.
- [x] `search_by_uniprot(uniprot_id, k, namespace=None)` tự lấy vector từ collection; mặc định namespace MF, không có bản ghi MF thì báo lỗi, không tự chuyển sang namespace khác.
- [x] `get_by_id(uniprot_id)` cho API ở [PPD-20](../PPD-20/plan.md).
- [x] Giới hạn `k` tối đa (mặc định 100), trả lỗi rõ khi `k` vượt giới hạn.

### Step 5 — Kiểm tra chất lượng
- [x] Chọn 5 protein đã biết chức năng, kiểm tra top-10 có họ protein liên quan.
- [x] Ghi kết quả kiểm tra thủ công vào ticket (mục 10).
- [x] So sánh HNSW và IVF_FLAT về độ chính xác và độ trễ.
- [x] Đo độ trễ trung bình cho `k=10` trên tập demo.

### Step 6 — Kiểm thử tự động
- [x] Test upsert idempotent trên 10 bản ghi mẫu.
- [x] Test `search_by_uniprot` trả về chính protein đó ở vị trí đầu.
- [x] Test collection rỗng trả về danh sách rỗng, không lỗi.
- [x] Test thêm: lọc theo namespace, `get_by_id`, sai chiều vector, sai `k`, lệch chiều collection, mở lại store.

## 6. Kiểm thử và kiểm chứng

- Số bản ghi trong collection bằng số protein có embedding (300 = 100 protein × 3 model).
- Truy vấn top-k trả về protein có chức năng liên quan (kiểm tra thủ công, mục 10).
- Dữ liệu còn sau khi mở lại tiến trình.
- Độ trễ truy vấn dưới 100 ms cho `k=10`.
- Test: `cd processing && pytest -q tests/test_vector_db.py` → 10 passed.

## 7. Định nghĩa hoàn thành (DoD)

- [x] Collection có đủ embedding của tập MVP, kèm metadata.
- [x] Index cosine hoạt động, có tham số ghi lại.
- [x] Script upsert idempotent.
- [x] Có kiểm tra chất lượng truy vấn trên vài trường hợp.
- [x] Có hàm truy vấn sẵn sàng cho [PPD-20](../PPD-20/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Mất dữ liệu khi restart | Phải nạp lại | File Milvus Lite trên đĩa; upsert lại chỉ vài giây |
| Chiều vector thay đổi | Không insert được | Ghi chiều vào config (1536), tạo collection mới có version |
| Kết quả ANN kém chính xác | Demo sai | So sánh tham số, kiểm tra thủ công |
| Milvus ngốn RAM | Máy chậm | Dùng Milvus Lite; chỉ chuyển sang Milvus server khi lên dữ liệu thật |

## 9. Câu hỏi mở

- Có cần collection riêng cho từng namespace GO không? (Hiện dùng chung một collection, lọc bằng trường `namespace`.)
- Có lưu cả embedding của protein chưa có nhãn GO không? (Hiện lưu tất cả protein có embedding; 100/100 protein demo đều có embedding.)

## 10. Kết quả

### Đã chạy

```bash
cd processing
python -m vector_db upsert                  # lần 1: inserted 300, collection_size 300
python -m vector_db upsert                  # lần 2: skipped 300, updated 0, collection_size 300
python -m vector_db info                    # 300 bản ghi, dim 1536, HNSW, COSINE
python -m vector_db get --uniprot Q6P444    # 3 bản ghi: BP, CC, MF
python -m vector_db search --uniprot Q6P444 --k 10
```

- Upsert 300 bản ghi từ output PPD-11 (`inference_version` `deepfri-gcn-cpu-0.1+599ae731`), không lỗi.
- Chạy lại: 300 bản ghi bỏ qua, số bản ghi không đổi.

### Độ chính xác và độ trễ (100 protein, k=10, namespace MF)

| Index | recall@10 so với cosine đầy đủ | trung bình | p95 |
| --- | --- | --- | --- |
| HNSW (đang dùng) | 0,999 | 25,2 ms | 33,2 ms |
| IVF_FLAT | 1,000 | 712,0 ms | 894,0 ms |

- HNSW đạt ngưỡng dưới 100 ms; IVF_FLAT chậm hơn nhiều trên Milvus Lite (và cảnh báo cần ≥ 4.992 điểm để cluster 128 centroid) nên giữ HNSW.

### Kiểm tra chất lượng thủ công (5 protein, top-10 MF)

Đo tỉ lệ GO dự đoán trùng nhau giữa protein truy vấn và hàng xóm top-10 (top-10 GO mỗi namespace của PPD-11):

| Protein | Gene | Hàng xóm đầu | Tỉ lệ GO trùng (top-10) |
| --- | --- | --- | --- |
| Q6P444 | MTFR2 | P23759 (PAX7, 0,909), Q9H0K4 (RSPH6A, 0,900), Q5SW24 (DACT2, 0,894) | 0,32 |
| P23759 | PAX7 | P49335 (POU3F4, 0,956), Q5SW24 (DACT2, 0,955), Q9H0K4 (RSPH6A, 0,946) | 0,43 |
| Q9H0K4 | RSPH6A | Q5SW24 (DACT2, 0,956), P23759 (PAX7, 0,946), Q12979 (ABR, 0,944) | 0,40 |
| Q5SW24 | DACT2 | Q9H0K4 (RSPH6A, 0,956), P23759 (PAX7, 0,955), Q14123 (PDE1C, 0,940) | 0,43 |
| Q14123 | PDE1C | Q5SW24 (DACT2, 0,940), P23759 (PAX7, 0,933), Q12979 (ABR, 0,932) | 0,32 |

- Trung bình 0,38 so với 0,21 khi ghép cặp ngẫu nhiên: hàng xóm gần có liên quan chức năng hơn ngẫu nhiên, nhưng tín hiệu còn yếu.
- Điểm cosine giữa các protein đều cao (0,89–0,96), kể cả khác họ. Có thể do embedding DeepFRI GCN với ReLU phân bố lệch; cần xem lại khi có nhiều protein hơn.
- Kết luận: đủ để chạy demo và cho PPD-20 gọi, chưa đủ để khẳng định chất lượng sinh học.

### Đã thêm

- `processing/vector_db/`: `schema.py`, `store.py`, `cli.py`, `__main__.py`, `config.yaml`, `README.md`.
- `processing/tests/test_vector_db.py` (10 test).
- `processing/requirements.txt`: thêm `pymilvus`, `milvus-lite`.
- Output: `ingestion/data/processed/vector_db/milvus_lite.db/`.

### Còn lại

- Chuyển sang Milvus server khi lên tập dữ liệu thật.
- Đo lại chất lượng khi có nhiều protein hơn; xem xét chuẩn hóa hoặc giảm chiều embedding nếu cosine quá cao.
- Chọn embedding MF/BP/CC nào cho tìm kiếm tương đồng cấu trúc trong PPD-20 (hiện mặc định MF).
