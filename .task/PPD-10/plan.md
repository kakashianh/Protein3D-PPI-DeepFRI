# PPD-10 — Thiết lập môi trường DeepFRI (Docker) và chạy inference mẫu

**Epic:** PPD-2 (DeepFRI Structure Encoder) · **Nhãn:** `model`, `setup` · **Trạng thái:** Done
**Bàn giao cho:** [PPD-11](../PPD-11/plan.md), [PPD-12](../PPD-12/plan.md)

## 1. Mục tiêu

Dựng môi trường chạy được DeepFRI trong Docker. Code gốc dùng TensorFlow/Keras phiên bản cũ, nên cần khóa phiên bản thư viện. Sau đó chạy inference trên vài protein mẫu và đối chiếu kết quả với repo gốc.

## 2. Phạm vi

### Trong phạm vi
- Docker image chạy được DeepFRI pretrained.
- Chạy inference trên 3–5 protein mẫu, có kết quả đối chiếu.
- Tài liệu phiên bản Python/TF/CUDA đã kiểm chứng.
- Kiểm tra license của repo gốc.

### Ngoài phạm vi
- Train lại DeepFRI → không làm, chỉ dùng pretrained.
- Batch inference trên PySpark → [PPD-11](../PPD-11/plan.md).
- Train GO head → [PPD-13](../PPD-13/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-5](../PPD-5/plan.md) | Đi trước | File mmCIF mẫu cho protein thử nghiệm |
| [PPD-7](../PPD-7/plan.md) | Đi trước | Bảng residue để kiểm tra thứ tự chuỗi |
| [PPD-8](../PPD-8/plan.md) | Đi trước | Contact map mẫu làm đầu vào DeepFRI |
| [PPD-11](../PPD-11/plan.md) | Đi sau | Dùng image và hàm inference đã kiểm chứng |
| [PPD-12](../PPD-12/plan.md) | Đi sau | Định nghĩa chiều và kiểu embedding để lưu Milvus |

## 4. Thiết kế

### 4.1 Phiên bản môi trường (dự kiến, xác nhận khi chạy)
| Thành phần | Phiên bản |
| --- | --- |
| Python | 3.7 hoặc 3.8 |
| TensorFlow | 1.15 hoặc 2.x ở chế độ `tf.compat.v1` |
| CUDA / cuDNN | Theo TF, hoặc chạy CPU cho MVP |
| NumPy | `< 1.20` nếu cần tương thích TF1 |

Ghi lại phiên bản thực tế đã chạy được vào `docs/env_deepfri.md`.

### 4.2 Cấu trúc image
```
docker/deepfri/Dockerfile
docker/deepfri/requirements.txt
docker/deepfri/entrypoint.sh
models/deepfri/  (weights tải từ release chính thức)
```

### 4.3 Giao diện dự kiến cho [PPD-11](../PPD-11/plan.md)
```python
predict(sequence: str, contact_map: np.ndarray, model: str = "GCN") -> dict
# {"embedding": np.ndarray (1024,), "go_scores": {go_id: float}}
```

## 5. Các bước triển khai

### Step 1 — Khảo sát repo gốc
- [x] Đọc README và yêu cầu môi trường của DeepFRI.
- [x] Kiểm tra license và ghi kết luận vào `docs/license_deepfri.md`.
- [x] Liệt kê weight có sẵn (MF, BP, CC) và kích thước file.
- [x] Xác định cách DeepFRI nhận contact map (ngưỡng, chuẩn hóa, shape).

### Step 2 — Dựng Docker image
- [x] Viết Dockerfile base `python:3.8-slim`, cài thư viện theo `requirements.txt`.
- [x] Chạy được trên CPU trước, thêm biến thể GPU sau nếu có.
- [x] Mount thư mục `models/` thay vì copy weight vào image.
- [x] Kiểm tra image size và thời gian build.

### Step 3 — Chạy inference mẫu
- [x] Chọn 3 protein có cấu trúc PDB và 2 protein AlphaFold.
- [x] Chạy DeepFRI với contact map từ [PPD-8](../PPD-8/plan.md), ngưỡng 10 Å.
- [x] Lưu kết quả mẫu vào `docs/samples/deepfri_output.json`.
- [x] So sánh top-10 GO score với kết quả repo gốc, ghi sai lệch.

### Step 4 — Đóng gói hàm inference
- [x] Viết `predict()` như giao diện ở mục 4.3.
- [x] Kiểm tra embedding có chiều cố định, kiểu float32, chuẩn hóa L2.
- [x] Xử lý protein quá dài (cắt hoặc chia đoạn) và ghi rõ quy tắc.
- [x] Thêm chế độ `--dry-run` để kiểm tra input mà không load model.

### Step 5 — Tài liệu và kiểm thử
- [x] Viết `docs/env_deepfri.md`: phiên bản, cách build, cách chạy.
- [x] Viết smoke test so sánh 1 protein với output đã lưu.
- [x] Đo thời gian inference trung bình mỗi protein trên CPU.
- [x] Ghi giới hạn: độ dài tối đa, protein thiếu Cα, protein nhiều chain.

## 6. Kiểm thử và kiểm chứng

- Kết quả mẫu trùng khớp (trong sai số cho phép) với repo gốc.
- Model chạy được cho cả cấu trúc PDB và AlphaFold.
- Image build lại được trên máy sạch từ Dockerfile.

## 7. Định nghĩa hoàn thành (DoD)

- [x] Có image Docker build được và chạy được inference.
- [x] Có tài liệu phiên bản Python/TF/CUDA đã kiểm chứng.
- [x] Có kết quả mẫu đối chiếu với repo gốc.
- [x] Đã kiểm tra license trước khi dùng trong sản phẩm.
- [x] Hàm `predict()` sẵn sàng cho [PPD-11](../PPD-11/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| TF1 không cài được trên Python mới | Không build được | Khóa Python 3.8, dùng `tf.compat.v1` |
| Weight không khớp phiên bản code | Sai kết quả | Dùng đúng release, kiểm tra checksum |
| License hạn chế dùng thương mại | Rủi ro pháp lý | Ghi rõ trong tài liệu, hỏi trước khi triển khai |
| Chậm trên CPU | Batch lâu | Đo throughput, cân nhắc GPU cho [PPD-11](../PPD-11/plan.md) |

## 9. Câu hỏi mở

- MVP chạy CPU hay GPU?
- Có cần hỗ trợ model CNN bên cạnh GCN không?

## 10. Kết quả thực hiện (2026-12-13)

### Môi trường đã kiểm chứng

| Thành phần | Phiên bản |
| --- | --- |
| Base image | `python:3.8-slim` |
| TensorFlow | `tensorflow-cpu==2.13.1` (Keras 2.13.1), CPU |
| NumPy | `1.24.3` (1.24.4 xung đột với TF 2.13.1) |
| h5py / Biopython / scikit-learn | `3.9.0` / `1.81` / `1.3.2` |
| Code DeepFRI | commit `3bd6c7eae67894ccedbe1117e33b3abe544bca71` |
| Weight | `newest_trained_models.tar.gz` (CPU), 872 MB, sha256 `5eeb6de4962910b1e25efe963f6ae7fcad898bd5c519e2c387e171fc5993733c` |

- Image: `protein3d-deepfri:0.1`, **592 MB**. Weight không nằm trong image, mount ở `/models`.
- Thời gian build: khoảng 6 phút khi pip cache trống; khoảng 1–2 phút khi đã cache. Chưa đo chính xác từng lần.
- Chi tiết: `docs/env_deepfri.md`.

### License

- Code: **BSD 3-Clause** (Flatiron Institute, 2021). Dùng được cho sản phẩm nếu giữ bản quyền.
- Weight: không có license riêng, coi là dữ liệu nghiên cứu. Hỏi Flatiron trước khi dùng thương mại.
- Ghi ở `docs/license_deepfri.md`.

### Chạy thật trên 100 protein demo

Đầu vào: bảng `residues` (PPD-7), contact map 10 Å (PPD-8), bảng `splits` của `v1.0-demo100` (PPD-9).

| Bước | Kết quả | Thời gian |
| --- | --- | --- |
| `--dry-run` | 100/100 protein đúng cặp chuỗi–contact map, chia 80/10/10 | 3,7 giây |
| Nạp 3 model MF, BP, CC | 942 / 3.442 / 555 GO term | 12,3 giây |
| Inference MF (100 protein) | 100 embedding | 265,1 giây |
| Inference BP (100 protein) | 100 embedding | 268,6 giây |
| Inference CC (100 protein) | 100 embedding | 244,2 giây |
| Ghi Parquet | 300 embedding, 3.000 dòng GO, 0 lỗi | 0,9 giây |
| **Tổng trong container** | 100/100 protein, 0 lỗi | **793,2 giây (13,2 phút)** |

- Tốc độ: khoảng 2,6 giây/protein/namespace trên 4 core CPU, khoảng 7,9 giây/protein cho cả 3 namespace.
- Embedding: chiều **1536** (`GCNN_concatenate`, tổng theo residue), `float32`, chuẩn hóa L2, norm = 1.
- Không protein nào bị cắt (`truncated = 0`); protein dài nhất dưới 1500 residue.
- Nguồn cấu trúc: 58 PDB, 42 AlphaFold (khớp PPD-5).
- Docker Desktop trên Windows thêm khoảng 1 phút khởi động container trên bind mount; con số 793,2 giây chỉ tính trong Python.

### Đối chiếu với repo gốc

- Dùng chính `deepfrier.Predictor` của repo gốc, chạy `predict.py` trên file `.npz` dựng từ contact map của PPD-8.
- 8 protein: 3 PDB (K9M1U5, O15460, O43543) và 5 AlphaFold (A0A024RBG1, A6NG13, O00626, O14925, O60359).
- Kết quả: **max_abs_diff = 0.0**, **mean_abs_diff = 0.0**, top-10 trùng cả thứ tự, cho cả MF, BP, CC.
- Ghi ở `docs/samples/upstream_compare.json`.

### Giao diện cho PPD-11

- `DeepFRIPredictor(models_dir, ontology).predict(sequence, contact_map)` trả về `embedding` (float32, 1536, chuẩn hóa L2), `go_scores` (dict GO → điểm), `model_name`, `tensorflow_version`.
- Dùng `contact_adjacency()` để đổi contact map 0/1 hoặc bản đồ khoảng cách thành ma trận kề có self-loop.
- Chạy batch: `python -m deepfri_infer --ids-file ... --dataset-version v1.0-demo100`.
- Test: 13 test đơn vị (không cần TF) + 1 smoke test (cần weight, chạy trong image, pass).

### File đã thêm

- `docker/deepfri/` — `Dockerfile`, `requirements.txt`, `entrypoint.sh`.
- `processing/deepfri_infer/` — `core.py`, `predictor.py`, `job.py`, `cli.py`, `README.md`.
- `processing/tests/test_deepfri_infer.py`, `processing/tests/test_deepfri_smoke.py`.
- `docs/` — `env_deepfri.md`, `license_deepfri.md`, `samples/deepfri_output.json`, `samples/upstream_compare.json`.
- `docker-compose.yml` — service `deepfri` (profile `tools`).
- `.gitignore` — thêm `models/`.

### Còn lại

- [ ] Chạy lại trên GPU để đo throughput (ngoài phạm vi MVP).
- [ ] Chọn ngưỡng điểm GO khi ghi bảng (hiện chỉ lấy top-10).
