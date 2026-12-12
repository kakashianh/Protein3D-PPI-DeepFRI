# PPD-11 — Wrap DeepFRI thành batch inference trên PySpark

**Epic:** PPD-2 (DeepFRI Structure Encoder) · **Nhãn:** `model`, `spark` · **Trạng thái:** To Do
**Phụ thuộc:** [PPD-8](../PPD-8/plan.md), [PPD-10](../PPD-10/plan.md)
**Bàn giao cho:** [PPD-12](../PPD-12/plan.md), [PPD-13](../PPD-13/plan.md), [PPD-15](../PPD-15/plan.md), [PPD-16](../PPD-16/plan.md), [PPD-19](../PPD-19/plan.md)

## 1. Mục tiêu

Đóng gói DeepFRI thành hàm inference nhận chuỗi và contact map, trả về embedding mức protein và điểm GO. Chạy batch trên toàn bộ tập MVP bằng PySpark `mapInPandas`, sao cho lỗi của một protein không làm hỏng cả batch.

## 2. Phạm vi

### Trong phạm vi
- Pipeline Spark: đọc `residues` + `contacts`, gọi DeepFRI, ghi `embeddings` và `go_predictions`.
- Xử lý lỗi từng protein, ghi log và bảng lỗi.
- Đo throughput trên tập MVP, ghi vào ticket.
- Cache kết quả để chạy lại không tính lại.

### Ngoài phạm vi
- Cài đặt môi trường DeepFRI → [PPD-10](../PPD-10/plan.md).
- Lưu embedding vào Milvus → [PPD-12](../PPD-12/plan.md).
- Train GO head → [PPD-13](../PPD-13/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-8](../PPD-8/plan.md) | Đi trước | Contact map `.npy` hoặc bảng cạnh để dựng ma trận |
| [PPD-10](../PPD-10/plan.md) | Đi trước | Image Docker và hàm `predict()` đã kiểm chứng |
| [PPD-12](../PPD-12/plan.md) | Đi sau | Ghi embedding và GO score vào Milvus theo UniProt ID |
| [PPD-13](../PPD-13/plan.md) | Đi sau | Dùng bảng `embeddings` làm feature train GO head |
| [PPD-15](../PPD-15/plan.md) | Đi sau | Dùng embedding làm node feature cho PyG |
| [PPD-16](../PPD-16/plan.md) | Đi sau | GNN dùng cùng embedding, cùng split |
| [PPD-19](../PPD-19/plan.md) | Đi sau | Cấu hình "DeepFRI-only" đọc trực tiếp `go_predictions` |
| [PPD-6](../PPD-6/plan.md) | Đi trước | Bảng `proteins` để join `sequence` |

## 4. Thiết kế

### 4.1 Luồng dữ liệu
```
proteins (sequence)  ─┐
residues             ─┼─> group by uniprot_id ─> DeepFRI.predict ─> embeddings
contacts             ─┘                                      └────> go_predictions
```

### 4.2 Bảng `embeddings` (Parquet, `processed/embeddings/`)
| Cột | Kiểu | Ghi chú |
| --- | --- | --- |
| `uniprot_id` | string | |
| `model_name` | string | `GCN` / `CNN` |
| `embedding` | array<float> | Chiều cố định, ví dụ 1024 |
| `structure_source` | string | `pdb` / `alphafold` |
| `length` | int | Số residue đưa vào model |
| `inference_version` | string | Phiên bản code + weight |

### 4.3 Bảng `go_predictions` (Parquet, `processed/go_predictions/`)
| Cột | Kiểu | Ghi chú |
| --- | --- | --- |
| `uniprot_id` | string | |
| `namespace` | string | `MF`, `BP`, `CC` |
| `go_id` | string | |
| `score` | double | Xác suất 0–1 |
| `model_name` | string | |
| `inference_version` | string | |

### 4.4 Quy tắc chạy
- Batch size 16–32 protein mỗi pandas batch, đo lại tùy RAM.
- Chỉ chạy lại protein chưa có `inference_version` hiện tại.
- Ghi bảng `inference_errors` (uniprot_id, error_type, message, timestamp).

### 4.5 Chạy trên Colab free (tùy chọn)

- Colab free: GPU T4 16 GB, phiên khoảng 12 giờ, RAM khoảng 12 GB, disk bị xoá sau phiên.
- Cách gọn nhất: copy `processed/contact_maps/` (hoặc bảng cạnh) và `proteins.sequence` lên, chạy `predict()` bằng Python, không cần Spark.
- Kích thước cần đưa lên cho 100 protein demo: contact map `.npy` khoảng 0,3 MB/protein, tổng khoảng 30 MB. Bảng cạnh nhỏ hơn nhiều.
- Không đưa `raw/*.cif` lên Colab.
- Chưa đo throughput trên Colab. Đo ở Step 5 và ghi lại.

## 5. Các bước triển khai

### Step 1 — Khung job
- [ ] Tạo `models/deepfri_batch/` với `job.py`, `udf.py`, `config.yaml`.
- [ ] Đọc config: batch size, số partition, đường dẫn model, ngưỡng cắt độ dài.
- [ ] Thêm cột `inference_version` (hash của config + weight) vào output.

### Step 2 — Chuẩn bị input cho từng protein
- [ ] Join `proteins` với `residues` theo `uniprot_id`, sắp xếp theo `residue_index`.
- [ ] Dựng lại `sequence` từ bảng residue, đối chiếu với UniProt (cảnh báo nếu lệch).
- [ ] Nạp contact map dạng `.npy`; nếu thiếu, thử dựng từ bảng cạnh.
- [ ] Bỏ qua protein thiếu contact map hoặc thiếu Cα, ghi log.

### Step 3 — Gọi DeepFRI trong UDF
- [ ] Load model một lần cho mỗi executor, không load trong mỗi batch.
- [ ] Gọi `predict()` từ [PPD-10](../PPD-10/plan.md), bọc `try/except` cho từng protein.
- [ ] Khi lỗi, trả về dòng null cho protein đó và ghi vào `inference_errors`.
- [ ] Kiểm tra kiểu và chiều của embedding trước khi ghi.

### Step 4 — Ghi kết quả và cache
- [ ] Ghi Parquet partition theo `model_name`.
- [ ] Ghi manifest `processed/embeddings/_manifest.json` (số protein, version, thời gian).
- [ ] Bỏ qua protein đã có embedding cùng `inference_version` ở lần chạy sau.
- [ ] Thêm tùy chọn `--force` để tính lại.

### Step 5 — Đo throughput
- [ ] Chạy trên 100 protein, đo thời gian và số protein/giây.
- [ ] Chạy trên toàn bộ MVP, ghi tổng thời gian, số lỗi, tỉ lệ thành công.
- [ ] Ghi kết quả vào comment của ticket này.
- [ ] So sánh chạy 1 executor và nhiều executor.

### Step 6 — Kiểm thử
- [ ] Test 1 protein so với output mẫu của [PPD-10](../PPD-10/plan.md).
- [ ] Test batch có 1 protein lỗi: các protein khác vẫn ra kết quả.
- [ ] Test chạy lại: không tính lại protein đã có.
- [ ] Test protein quá dài bị cắt theo quy tắc đã chọn.

## 6. Kiểm thử và kiểm chứng

- Embedding của cùng protein giống nhau qua hai lần chạy.
- Số dòng `embeddings` bằng số protein thành công.
- Tổng protein thành công + lỗi bằng tổng protein đầu vào.
- Top GO score của 3 protein đã biết khớp với kiến thức chuyên môn.

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Chạy hết tập MVP, có embedding và điểm GO cho từng protein.
- [ ] Throughput đo được và ghi lại trong ticket.
- [ ] Lỗi từng protein không làm hỏng cả batch.
- [ ] Chạy lại không tính lại kết quả đã có.
- [ ] Bàn giao bảng `embeddings` cho [PPD-12](../PPD-12/plan.md), [PPD-13](../PPD-13/plan.md), [PPD-15](../PPD-15/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Load model lặp lại | Rất chậm | Load theo executor, dùng broadcast weight |
| Hết RAM khi batch lớn | Job chết | Batch nhỏ, đo lại, giới hạn độ dài protein |
| Chuỗi dựng lại khác UniProt | Kết quả sai | Cảnh báo lệch, log rõ protein bị ảnh hưởng |
| Kết quả không tái tạo | Không so sánh được | Ghi `inference_version`, seed, version TF |

## 9. Câu hỏi mở

- Cắt protein dài ở bao nhiêu residue?
- Có cần chạy cả model CNN và GCN để so sánh không?
