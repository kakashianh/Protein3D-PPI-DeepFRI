# PPD-12 — Lưu embedding cấu trúc vào Milvus và truy vấn ANN

**Epic:** PPD-2 (DeepFRI Structure Encoder) · **Nhãn:** `model`, `vector-db` · **Trạng thái:** To Do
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
| `uniprot_id` | VARCHAR(16), primary | |
| `embedding` | FLOAT_VECTOR(1024) | Chiều lấy từ [PPD-11](../PPD-11/plan.md) |
| `gene_name` | VARCHAR(64) | |
| `structure_source` | VARCHAR(16) | `pdb` / `alphafold` |
| `go_predicted` | VARCHAR(1024) | Danh sách `go_id:score` nối bằng dấu phẩy |
| `namespace_top` | VARCHAR(16) | Namespace của nhãn điểm cao nhất |
| `inference_version` | VARCHAR(64) | |
| `updated_at` | INT64 | Unix timestamp |

### 4.2 Index
- `index_type`: HNSW, `metric_type`: COSINE, `M=16`, `efConstruction=200`.
- Tham số tìm kiếm mặc định: `ef=64`.
- Ghi lại tham số trong `config/milvus.yaml` để so sánh sau.

### 4.3 Quy tắc upsert
- Khóa chính `uniprot_id`, upsert theo lô 500–1000 bản ghi.
- Chỉ upsert bản ghi có `inference_version` khác bản ghi hiện có.
- Chuẩn hóa vector L2 trước khi insert để cosine ổn định.

## 5. Các bước triển khai

### Step 1 — Dựng Milvus
- [ ] Thêm service `milvus` (standalone) và `minio` vào `docker-compose.yml`.
- [ ] Dùng volume cố định cho dữ liệu Milvus.
- [ ] Viết script `scripts/wait_for_milvus.py` chờ service sẵn sàng.
- [ ] Kiểm tra dữ liệu còn lại sau khi restart container.

### Step 2 — Tạo schema và index
- [ ] Viết `vector_db/schema.py` định nghĩa collection và index idempotent.
- [ ] Thêm hàm `ensure_collection()` tạo nếu chưa có, không xóa dữ liệu cũ.
- [ ] Kiểm tra chiều vector khớp cấu hình, báo lỗi rõ nếu lệch.

### Step 3 — Script upsert
- [ ] Đọc `embeddings` và `go_predictions` từ volume.
- [ ] Join thêm `gene_name` từ bảng `proteins` của [PPD-6](../PPD-6/plan.md).
- [ ] Upsert theo lô, log số bản ghi thêm mới và cập nhật.
- [ ] Chạy lại hai lần: số bản ghi không tăng, dữ liệu không đổi.

### Step 4 — Truy vấn ANN
- [ ] Viết `search_by_vector(vec, k)`, trả về `uniprot_id`, `score`, `gene_name`.
- [ ] Viết `search_by_uniprot(uniprot_id, k)` tự lấy vector từ collection.
- [ ] Viết `get_by_id(uniprot_id)` cho API ở [PPD-20](../PPD-20/plan.md).
- [ ] Giới hạn `k` tối đa, trả lỗi rõ khi `k` vượt giới hạn.

### Step 5 — Kiểm tra chất lượng
- [ ] Chọn 5 protein đã biết chức năng, kiểm tra top-10 có họ protein liên quan.
- [ ] Ghi kết quả kiểm tra thủ công vào ticket.
- [ ] So sánh HNSW và IVF về độ chính xác và độ trễ.
- [ ] Đo độ trễ trung bình cho `k=10` trên tập MVP.

### Step 6 — Kiểm thử tự động
- [ ] Test upsert idempotent trên 10 bản ghi mẫu.
- [ ] Test `search_by_uniprot` trả về chính protein đó ở vị trí đầu.
- [ ] Test collection rỗng trả về danh sách rỗng, không lỗi.

## 6. Kiểm thử và kiểm chứng

- Số bản ghi trong collection bằng số protein có embedding.
- Truy vấn top-k trả về protein có chức năng liên quan (kiểm tra thủ công).
- Dữ liệu còn sau khi restart Docker.
- Độ trễ truy vấn dưới 100 ms cho `k=10`.

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Collection có đủ embedding của tập MVP, kèm metadata.
- [ ] Index cosine hoạt động, có tham số ghi lại.
- [ ] Script upsert idempotent.
- [ ] Có kiểm tra chất lượng truy vấn trên vài trường hợp.
- [ ] Có hàm truy vấn sẵn sàng cho [PPD-20](../PPD-20/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Mất dữ liệu khi restart | Phải nạp lại | Volume cố định, kiểm tra sau restart |
| Chiều vector thay đổi | Không insert được | Ghi chiều vào config, tạo collection mới có version |
| Kết quả ANN kém chính xác | Demo sai | So sánh tham số, kiểm tra thủ công |
| Milvus ngốn RAM | Máy chậm | Standalone, giới hạn dung lượng, dùng IVF nếu cần |

## 9. Câu hỏi mở

- Có cần collection riêng cho từng namespace GO không?
- Có lưu cả embedding của protein chưa có nhãn GO không?
