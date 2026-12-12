# PPD-13 — Train GO head trên embedding DeepFRI (chỉ train lớp đầu)

**Epic:** PPD-2 (DeepFRI Structure Encoder) · **Nhãn:** `model` · **Trạng thái:** To Do
**Phụ thuộc:** [PPD-9](../PPD-9/plan.md), [PPD-11](../PPD-11/plan.md)
**Bàn giao cho:** [PPD-16](../PPD-16/plan.md), [PPD-19](../PPD-19/plan.md), [PPD-18](../PPD-18/plan.md)

## 1. Mục tiêu

Train một lớp phân loại đa nhãn (GO head) trên embedding DeepFRI đã trích xuất. Chỉ train lớp đầu để giữ chi phí thấp. Kết quả là baseline "structure-only" cho các so sánh ở [PPD-16](../PPD-16/plan.md) và [PPD-19](../PPD-19/plan.md).

## 2. Phạm vi

### Trong phạm vi
- MLP nhỏ trên embedding, phân loại đa nhãn theo từng namespace (MF, BP, CC).
- Dùng split từ [PPD-9](../PPD-9/plan.md), không dùng test khi chọn siêu tham số.
- Checkpoint, log train/val.
- Lưu điểm dự đoán để [PPD-18](../PPD-18/plan.md) tính metric.

### Ngoài phạm vi
- Fine-tune DeepFRI → không làm.
- GNN trên đồ thị PPI → [PPD-16](../PPD-16/plan.md).
- Baseline ESM-2 → [PPD-19](../PPD-19/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-11](../PPD-11/plan.md) | Đi trước | Bảng `embeddings` (feature đầu vào) |
| [PPD-9](../PPD-9/plan.md) | Đi trước | Bảng `splits` và `go_annotations_filtered` (nhãn) |
| [PPD-18](../PPD-18/plan.md) | Đi sau | Tính Fmax, AUPR, Smin trên điểm dự đoán |
| [PPD-16](../PPD-16/plan.md) | Đi sau | So sánh GNN với baseline này, cùng split |
| [PPD-19](../PPD-19/plan.md) | Đi sau | Cấu hình "DeepFRI-only" dùng checkpoint này |
| [PPD-20](../PPD-20/plan.md) | Đi sau | Có thể dùng checkpoint để trả điểm GO khi demo |

## 4. Thiết kế

### 4.1 Kiến trúc
```
embedding (1024) -> Dropout(0.2) -> Linear(1024, 512) -> ReLU -> Dropout(0.2) -> Linear(512, n_go)
```
- Loss: `BCEWithLogitsLoss`, có `pos_weight` theo tần suất nhãn.
- Tối ưu: Adam, learning rate 1e-3, weight decay 1e-5.
- Early stopping theo `val Fmax` (tính bằng module của [PPD-18](../PPD-18/plan.md)).

### 4.2 Nhãn
- Chỉ giữ GO term có ít nhất N protein dương (ví dụ N=10) trong train.
- Loại term không xuất hiện ở train.
- Mỗi namespace train một head riêng, dùng chung embedding.

### 4.3 Output
```
models/go_head/{namespace}/checkpoint.pt
models/go_head/{namespace}/metrics.json
processed/go_head_predictions/{namespace}/*.parquet
```
Bảng `go_head_predictions`: `uniprot_id`, `go_id`, `score`, `namespace`, `split`, `model_version`.

### 4.4 Môi trường train: Colab free

| Giới hạn của Colab free | Giá trị |
| --- | --- |
| GPU | T4, 16 GB |
| Thời gian một phiên | khoảng 12 giờ |
| RAM | khoảng 12 GB |
| Disk | khoảng 80–100 GB, xoá sau khi ngắt phiên |

Kích thước dữ liệu cần đưa lên:

| Dữ liệu | 2.000–3.000 protein | 20.000 protein |
| --- | --- | --- |
| `embeddings` (1024 float32) | 8–12 MB | khoảng 80 MB |
| `splits` + nhãn GO đã lọc | vài MB | vài chục MB |

- Chỉ đưa lên Colab ba file: `splits`, `embeddings`, nhãn GO đã lọc.
- Không đưa `raw/*.cif` và `contact_maps/*.npy` lên Colab. 20.000 ma trận 269×269 float32 khoảng 5–6 GB, và Colab xoá disk sau phiên.
- Không crawl data trên Colab. Crawl ở local, xem [PPD-5](../PPD-5/plan.md) mục 4.4.
- Train GO head trên T4 chỉ mất vài phút đến vài chục phút với data cỡ này, nên Colab free là đủ.
- Chỉ tăng lên 5.000–10.000 protein khi Fmax trên val còn tăng sau khi tăng data.

## 5. Các bước triển khai

### Step 1 — Chuẩn bị dữ liệu
- [ ] Nạp `embeddings` và join với `splits` theo `uniprot_id` (ba file nhỏ ở mục 4.4, không cần raw).
- [ ] Tạo ma trận nhãn `Y` (protein × GO term) cho từng namespace.
- [ ] Kiểm tra không có protein test trong train; dừng nếu có.
- [ ] Lưu `label_encoder.json` map GO ID sang cột.

### Step 2 — Khung train
- [ ] Tạo `models/go_head/` với `dataset.py`, `train.py`, `predict.py`, `config.yaml`.
- [ ] Thêm seed cố định cho NumPy, PyTorch và dataloader.
- [ ] Log loss, Fmax val theo epoch ra file CSV và TensorBoard (tùy chọn).
- [ ] Lưu checkpoint tốt nhất theo val Fmax.

### Step 3 — Train và chọn siêu tham số
- [ ] Chạy grid nhỏ: hidden size {256, 512}, dropout {0.2, 0.5}, lr {1e-3, 5e-4}.
- [ ] Chỉ so sánh trên val, không xem test.
- [ ] Chạy ít nhất 3 seed cho cấu hình tốt nhất.
- [ ] Ghi bảng kết quả và độ lệch chuẩn vào ticket.

### Step 4 — Sinh dự đoán
- [ ] Chạy `predict.py` trên cả train/val/test để có điểm đầy đủ.
- [ ] Ghi Parquet `go_head_predictions` kèm `model_version`.
- [ ] Kiểm tra số dòng bằng số protein × số GO term hợp lệ.
- [ ] Xuất danh sách top-k nhãn cho mỗi protein để kiểm tra thủ công.

### Step 5 — Kiểm thử
- [ ] Test overfit 50 protein: loss giảm gần 0.
- [ ] Test dữ liệu có protein không nhãn dương: không lỗi.
- [ ] Test load checkpoint và sinh lại đúng điểm đã lưu.
- [ ] Kiểm tra điểm nằm trong [0, 1].

## 6. Kiểm thử và kiểm chứng

- Fmax val cao hơn mức ngẫu nhiên rõ ràng.
- Kết quả ổn định qua 3 seed (ghi độ lệch chuẩn).
- Không có protein test trong quá trình chọn siêu tham số.
- So sánh nhanh với top GO score của DeepFRI pretrained ở [PPD-11](../PPD-11/plan.md).

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Có checkpoint và log train/val cho cả ba namespace.
- [ ] Không dùng dữ liệu test khi chọn siêu tham số.
- [ ] Có kết quả đa seed kèm độ lệch chuẩn.
- [ ] Bảng dự đoán sẵn sàng cho [PPD-18](../PPD-18/plan.md) và [PPD-19](../PPD-19/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Nhãn mất cân bằng nặng | Model đoán toàn âm | `pos_weight`, chọn ngưỡng theo val |
| Test rò rỉ vào chọn model | Kết quả lạc quan sai | Chỉ dùng val, có test kiểm tra |
| Embedding trùng lặp | Học vẹt | Split theo cụm ở [PPD-9](../PPD-9/plan.md) |
| GO term quá hiếm | Metric nhiễu | Ngưỡng số dương tối thiểu |

## 9. Câu hỏi mở

- Ngưỡng số protein dương tối thiểu cho mỗi GO term là bao nhiêu?
- Có dùng thêm ontology propagation (true path rule) khi tính metric không?
