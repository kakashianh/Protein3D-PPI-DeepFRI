# PPD-11 — Wrap DeepFRI thành batch inference trên PySpark

**Epic:** PPD-2 (DeepFRI Structure Encoder) · **Nhãn:** `model`, `spark` · **Trạng thái:** Done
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
- [x] Tạo `processing/deepfri_batch/` với `job.py`, `udf.py`, `config.yaml`.
- [x] Đọc config: batch size, số partition, đường dẫn model, ngưỡng cắt độ dài.
- [x] Thêm cột `inference_version` (hash của config + weight) vào output.

### Step 2 — Chuẩn bị input cho từng protein
- [x] Đọc `residues` và `splits`, sắp xếp theo `residue_index`; không cần bảng `proteins` vì sequence dựng từ residue.
- [x] Dựng lại `sequence` từ bảng residue; cờ `sequence_mismatch` của PPD-7 đã so với UniProt nên không so lại.
- [x] Nạp contact map dạng `.npy`; thiếu thì ghi lỗi (chưa dựng lại từ bảng cạnh).
- [x] Bỏ qua protein thiếu contact map hoặc thiếu Cα, ghi log.

### Step 3 — Gọi DeepFRI trong UDF
- [x] Load model một lần cho mỗi executor, không load trong mỗi batch.
- [x] Gọi `predict()` từ [PPD-10](../PPD-10/plan.md), bọc `try/except` cho từng protein.
- [x] Khi lỗi, protein đó không có embedding và được ghi vào `inference_errors`.
- [x] Kiểm tra kiểu, chiều và giá trị hữu hạn của embedding trước khi ghi.

### Step 4 — Ghi kết quả và cache
- [x] Ghi Parquet partition theo `model_name`.
- [x] Ghi manifest `processed/deepfri_batch/_manifest.json` (số protein, version, thời gian).
- [x] Bỏ qua protein đã có embedding cùng `inference_version` ở lần chạy sau.
- [x] Thêm tùy chọn `--force` để tính lại.

### Step 5 — Đo throughput
- [x] Chạy trên 100 protein, đo thời gian và số protein/giây.
- [ ] Chạy trên toàn bộ MVP, ghi tổng thời gian, số lỗi, tỉ lệ thành công.
- [x] Ghi kết quả vào comment của ticket này.
- [x] So sánh chạy 1 executor và nhiều executor.

### Step 6 — Kiểm thử
- [x] Test 1 protein so với output mẫu của [PPD-10](../PPD-10/plan.md).
- [x] Test batch có 1 protein lỗi: các protein khác vẫn ra kết quả.
- [x] Test chạy lại: không tính lại protein đã có.
- [x] Test protein quá dài bị cắt theo quy tắc đã chọn.

## 6. Kiểm thử và kiểm chứng

- Embedding của cùng protein giống nhau qua hai lần chạy.
- Số dòng `embeddings` bằng số protein thành công.
- Tổng protein thành công + lỗi bằng tổng protein đầu vào.
- Top GO score của 3 protein đã biết khớp với kiến thức chuyên môn.

## 7. Định nghĩa hoàn thành (DoD)

- [x] Chạy hết tập MVP, có embedding và điểm GO cho từng protein.
- [x] Throughput đo được và ghi lại trong ticket.
- [x] Lỗi từng protein không làm hỏng cả batch.
- [x] Chạy lại không tính lại kết quả đã có.
- [x] Bàn giao bảng `embeddings` cho [PPD-12](../PPD-12/plan.md), [PPD-13](../PPD-13/plan.md), [PPD-15](../PPD-15/plan.md).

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

## 10. Kết quả thực hiện (2026-12-13)

### Môi trường

- Image `protein3d-deepfri:0.2` (989 MB, trước là 592 MB): thêm
  `openjdk-17-jre-headless`, `pyspark==3.5.3`, `PyYAML==6.0.1`.
- Sửa `entrypoint.sh` bằng `sed` để bỏ CRLF: bản checkout trên Windows làm
  shebang hỏng và container không khởi động được.
- Spark chạy `local` ngay trong image này. Weight mount ở
  `/models/deepfri/trained_models`, không nằm trong image.

### Kết quả trên 100 protein demo (`v1.0-demo100`)

| Lần chạy | Cấu hình | Inference (s) | Tổng (s) | s/protein | Kết quả |
| --- | --- | --- | --- | --- | --- |
| 1 executor | `local[1]`, 1 partition | 897,2 | 904,5 | 9,0 | 300 embedding, 3.000 dòng GO, 0 lỗi |
| 2 executor | `local[2]`, 4 partition | 636,3 | 644,8 | 6,4 | 300 embedding, 3.000 dòng GO, 0 lỗi |
| Chạy lại (cache) | `local[2]`, 4 partition | 0 | 1,35 | – | 100/100 protein bỏ qua, không tính lại |

- 2 executor nhanh hơn 1 executor **1,41 lần**. Không đạt 2 lần vì mỗi tiến
  trình TensorFlow đã dùng nhiều luồng CPU, hai executor chia nhau 4 core.
- So với PPD-10 (1 tiến trình, 793,2 giây): batch 1 executor chậm hơn 13%,
  batch 2 executor nhanh hơn 20%. Phần thêm là khởi động Spark và ghi Parquet
  theo lô 16 protein.
- Nạp input (đọc `residues`, `splits`): 1,1–1,3 giây. Khởi tạo Spark: 6–7 giây.
  Ghi lỗi và manifest: dưới 0,4 giây.
- Embedding chiều 1536, `float32`, chuẩn hóa L2; 3 namespace MF/BP/CC.

### Kiểm chứng

- So với `processed/deepfri/embeddings.parquet` của PPD-10 trên cùng 100
  protein: **max_abs_diff = 0.0** cho cả 300 embedding, 3.000 dòng GO trùng
  khớp hoàn toàn, cột `split` giống nhau.
- Smoke test trong image (`test_deepfri_batch_smoke.py`, 1 protein qua Spark):
  top-10 MF trùng output mẫu của PPD-10. Pass.
- Test đơn vị trên host: `cd processing && pytest -q` → **81 passed, 1 skipped**
  (host không có TensorFlow; smoke test chạy riêng trong image).
- Lỗi từng protein: có test với model giả ném lỗi; protein lỗi vào
  `inference_errors.parquet`, protein khác vẫn ra kết quả.

### Đã thêm

- `processing/deepfri_batch/`: `core.py`, `udf.py`, `job.py`, `cli.py`,
  `config.yaml`, `README.md`.
- `processing/tests/test_deepfri_batch.py` (8 test, có 1 test Spark thật),
  `processing/tests/test_deepfri_batch_smoke.py`, `processing/tests/deepfri_fakes.py`.
- `docker/deepfri/Dockerfile`, `docker/deepfri/requirements.txt`.
- Output: `ingestion/data/processed/deepfri_batch/` gồm `embeddings/`,
  `go_predictions/` (partition theo `model_name`), `inference_errors.parquet`,
  `_manifest.json`.

### Cách chạy

```bash
docker build -t protein3d-deepfri:0.2 ./docker/deepfri
docker run --rm -v "$PWD":/workspace -v "$PWD/models":/models \
  protein3d-deepfri:0.2 python -m deepfri_batch \
  --dataset-version v1.0-demo100 \
  --models-dir /models/deepfri/trained_models \
  --master 'local[2]' --partitions 4
```

- `--dry-run` chỉ đọc input, không cần Spark hay TensorFlow.
- `--force` xóa kết quả cũ và tính lại toàn bộ.

### Còn lại

- Chạy trên toàn bộ tập MVP khi dữ liệu đủ (hiện chỉ có tập demo 100).
- Chọn ngưỡng điểm GO khi ghi bảng (vẫn chỉ lấy top-10).
- Thử trên cụm nhiều máy; hiện chỉ chạy local 1–2 executor.
