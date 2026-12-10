# PPD-10 — Thiết lập môi trường DeepFRI (Docker) và chạy inference mẫu

**Epic:** PPD-2 (DeepFRI Structure Encoder) · **Nhãn:** `model`, `setup` · **Trạng thái:** To Do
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
- [ ] Đọc README và yêu cầu môi trường của DeepFRI.
- [ ] Kiểm tra license và ghi kết luận vào `docs/license_deepfri.md`.
- [ ] Liệt kê weight có sẵn (MF, BP, CC) và kích thước file.
- [ ] Xác định cách DeepFRI nhận contact map (ngưỡng, chuẩn hóa, shape).

### Step 2 — Dựng Docker image
- [ ] Viết Dockerfile base `python:3.8-slim`, cài thư viện theo `requirements.txt`.
- [ ] Chạy được trên CPU trước, thêm biến thể GPU sau nếu có.
- [ ] Mount thư mục `models/` thay vì copy weight vào image.
- [ ] Kiểm tra image size và thời gian build.

### Step 3 — Chạy inference mẫu
- [ ] Chọn 3 protein có cấu trúc PDB và 2 protein AlphaFold.
- [ ] Chạy DeepFRI với contact map từ [PPD-8](../PPD-8/plan.md), ngưỡng 10 Å.
- [ ] Lưu kết quả mẫu vào `docs/samples/deepfri_output.json`.
- [ ] So sánh top-10 GO score với kết quả repo gốc, ghi sai lệch.

### Step 4 — Đóng gói hàm inference
- [ ] Viết `predict()` như giao diện ở mục 4.3.
- [ ] Kiểm tra embedding có chiều cố định, kiểu float32, chuẩn hóa L2.
- [ ] Xử lý protein quá dài (cắt hoặc chia đoạn) và ghi rõ quy tắc.
- [ ] Thêm chế độ `--dry-run` để kiểm tra input mà không load model.

### Step 5 — Tài liệu và kiểm thử
- [ ] Viết `docs/env_deepfri.md`: phiên bản, cách build, cách chạy.
- [ ] Viết smoke test so sánh 1 protein với output đã lưu.
- [ ] Đo thời gian inference trung bình mỗi protein trên CPU.
- [ ] Ghi giới hạn: độ dài tối đa, protein thiếu Cα, protein nhiều chain.

## 6. Kiểm thử và kiểm chứng

- Kết quả mẫu trùng khớp (trong sai số cho phép) với repo gốc.
- Model chạy được cho cả cấu trúc PDB và AlphaFold.
- Image build lại được trên máy sạch từ Dockerfile.

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Có image Docker build được và chạy được inference.
- [ ] Có tài liệu phiên bản Python/TF/CUDA đã kiểm chứng.
- [ ] Có kết quả mẫu đối chiếu với repo gốc.
- [ ] Đã kiểm tra license trước khi dùng trong sản phẩm.
- [ ] Hàm `predict()` sẵn sàng cho [PPD-11](../PPD-11/plan.md).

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
