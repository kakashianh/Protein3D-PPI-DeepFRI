# PPD-13 — Train GO head trên embedding DeepFRI (chỉ train lớp đầu)

**Epic:** PPD-2 (DeepFRI Structure Encoder) · **Nhãn:** `model` · **Trạng thái:** Xong trên tập demo 100 protein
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
embedding (1536) -> Dropout(0.2) -> Linear(1536, hidden) -> ReLU -> Dropout(0.2) -> Linear(hidden, n_go)
```
- `hidden` chọn trong {256, 512}; `dropout` trong {0.2, 0.5}.
- Loss: `BCEWithLogitsLoss`, có `pos_weight` theo tần suất nhãn.
- Tối ưu: Adam, learning rate 1e-3, weight decay 1e-5.
- Early stopping theo `val Fmax` (tính bằng module của [PPD-18](../PPD-18/plan.md)).

### 4.2 Nhãn
- Chỉ giữ GO term có ít nhất N protein dương trong train. Chọn **N = 3** cho tập demo (N=10 quá chặt: MF chỉ còn 1 term, BP 0 term, CC 8 term).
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

| Dữ liệu | 100 protein demo |
| --- | --- |
| `embeddings` (1536 float32) | khoảng 0,6 MB |
| `splits` + nhãn GO đã lọc | dưới 1 MB |

- Chỉ đưa lên Colab ba file: `splits`, `embeddings`, nhãn GO đã lọc.
- Không cần đưa `raw/*.cif` lên Colab. 100 ma trận `.npy` chỉ khoảng 30 MB, nhưng train GO head không dùng đến.
- Không crawl data trên Colab. Crawl ở local, xem [PPD-5](../PPD-5/plan.md) mục 4.4.
- Train GO head với 100 protein chỉ mất vài giây trên T4, nên Colab free là quá đủ. Thực tế lần này chạy local bằng PyTorch CPU (torch 2.5.1+cpu) hết khoảng 19 giây, không cần Colab.
- **Đây là demo:** với 100 protein, Fmax chỉ để chứng minh pipeline chạy, không dùng để so sánh model. Muốn so sánh cần ít nhất 1.000 protein.

## 5. Các bước triển khai

### Step 1 — Chuẩn bị dữ liệu
- [x] Nạp `embeddings` và join với `splits` theo `uniprot_id` (ba file nhỏ ở mục 4.4, không cần raw).
  - Kết quả: đọc 3 file Parquet trong `ingestion/data/processed/`; 100 protein khớp nhau giữa `embeddings` và `splits` (80 train / 10 val / 10 test).
- [x] Tạo ma trận nhãn `Y` (protein × GO term) cho từng namespace.
  - Kết quả: MF 17 term, BP 15 term, CC 20 term (N=3, đếm trên train). Số dương train: MF 135, BP 62, CC 191.
- [x] Kiểm tra không có protein test trong train; dừng nếu có.
  - Kết quả: dataset train chỉ nạp `train` và `val`; `load_splits` báo lỗi nếu trùng `uniprot_id`, protein nằm ở 2 split hoặc split lạ. Không có protein test trong lúc train.
- [x] Lưu `label_encoder.json` map GO ID sang cột.
  - Kết quả: `models/go_head/{namespace}/label_encoder.json` cho cả ba namespace.

### Step 2 — Khung train
- [x] Tạo `models/go_head/` với `dataset.py`, `train.py`, `predict.py`, `config.yaml`.
  - Kết quả: code đặt ở `processing/go_head/` (thêm `model.py`, `metrics.py`, `cli.py`, `README.md`); đầu ra và checkpoint ghi vào `models/go_head/` (thư mục `models/` không commit).
- [x] Thêm seed cố định cho NumPy, PyTorch và dataloader.
  - Kết quả: `set_seed` đặt seed cho NumPy, PyTorch và `torch.Generator` dùng khi xáo thứ tự batch. Cùng seed cho cùng kết quả (có test).
- [x] Log loss, Fmax val theo epoch ra file CSV và TensorBoard (tùy chọn).
  - Kết quả: `ingestion/data/processed/go_head/{namespace}/train_seed{0,1,2}.csv` có cột `epoch, train_loss, val_fmax, val_threshold`. TensorBoard không làm (tùy chọn).
- [x] Lưu checkpoint tốt nhất theo val Fmax.
  - Kết quả: `models/go_head/{namespace}/checkpoint.pt` lưu seed có val Fmax cao nhất; `metrics.json` cạnh đó.

### Step 3 — Train và chọn siêu tham số
- [x] Chạy grid nhỏ: hidden size {256, 512}, dropout {0.2, 0.5}, lr {1e-3, 5e-4}.
  - Kết quả: 8 cấu hình × 3 namespace, mỗi lần 1 seed (seed 0). Kết quả từng cấu hình ở `grid_results.csv`.
- [x] Chỉ so sánh trên val, không xem test.
  - Kết quả: test không có trong dataset lúc train; grid và early stopping chỉ dùng val.
- [x] Chạy ít nhất 3 seed cho cấu hình tốt nhất.
  - Kết quả: 3 seed (0, 1, 2) cho cấu hình tốt nhất của mỗi namespace.
- [x] Ghi bảng kết quả và độ lệch chuẩn vào ticket.
  - Kết quả: xem mục 10.

### Step 4 — Sinh dự đoán
- [x] Chạy `predict.py` trên cả train/val/test để có điểm đầy đủ.
  - Kết quả: `python -m go_head predict` hết 0,45 giây cho 3 namespace.
- [x] Ghi Parquet `go_head_predictions` kèm `model_version`.
  - Kết quả: `ingestion/data/processed/go_head_predictions/{namespace}/predictions.parquet`, `model_version='go-head-mlp-0.1'`.
- [x] Kiểm tra số dòng bằng số protein × số GO term hợp lệ.
  - Kết quả: MF 1.700 = 100 × 17; BP 1.500 = 100 × 15; CC 2.000 = 100 × 20.
- [x] Xuất danh sách top-k nhãn cho mỗi protein để kiểm tra thủ công.
  - Kết quả: `top_terms.csv` (top 5) trong từng thư mục namespace.

### Step 5 — Kiểm thử
- [x] Test overfit 50 protein: loss giảm gần 0.
  - Kết quả: `test_overfit_50_proteins_loss_goes_to_zero` (train loss < 0,05 sau 300 epoch).
- [x] Test dữ liệu có protein không nhãn dương: không lỗi.
  - Kết quả: `test_protein_without_positive_labels_does_not_fail`; dữ liệu thật cũng có protein không nhãn.
- [x] Test load checkpoint và sinh lại đúng điểm đã lưu.
  - Kết quả: `test_checkpoint_reload_gives_the_same_scores`; đối chiếu checkpoint với `predictions.parquet` lệch tối đa 6e-8.
- [x] Kiểm tra điểm nằm trong [0, 1].
  - Kết quả: có kiểm tra trong `predict.py`; điểm thật nằm trong 0,317–0,572.
- [x] Test bổ sung: cùng seed cho cùng kết quả, lọc `min_positives`, `fmax`, chặn trùng split, bỏ nhãn âm, test không vào dataset train.
  - Kết quả: `processing/tests/test_go_head.py`, 12 test, tất cả pass.

## 6. Kiểm thử và kiểm chứng

- Fmax val cao hơn mức ngẫu nhiên rõ ràng.
- Kết quả ổn định qua 3 seed (ghi độ lệch chuẩn).
- Không có protein test trong quá trình chọn siêu tham số.
- So sánh nhanh với top GO score của DeepFRI pretrained ở [PPD-11](../PPD-11/plan.md).

## 7. Định nghĩa hoàn thành (DoD)

- [x] Có checkpoint và log train/val cho cả ba namespace.
- [x] Không dùng dữ liệu test khi chọn siêu tham số.
- [x] Có kết quả đa seed kèm độ lệch chuẩn.
- [x] Bảng dự đoán sẵn sàng cho [PPD-18](../PPD-18/plan.md) và [PPD-19](../PPD-19/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Nhãn mất cân bằng nặng | Model đoán toàn âm | `pos_weight`, chọn ngưỡng theo val |
| Test rò rỉ vào chọn model | Kết quả lạc quan sai | Chỉ dùng val, có test kiểm tra |
| Embedding trùng lặp | Học vẹt | Split theo cụm ở [PPD-9](../PPD-9/plan.md) |
| GO term quá hiếm | Metric nhiễu | Ngưỡng số dương tối thiểu |

## 9. Câu hỏi mở

- Ngưỡng số protein dương tối thiểu cho mỗi GO term là bao nhiêu? → Chọn N=3 cho tập demo; N=10 cho kết quả quá ít term (MF 1, BP 0, CC 8). Có thể đổi bằng `--min-positives`.
- Có dùng thêm ontology propagation (true path rule) khi tính metric không? → Chưa dùng ở PPD-13; để PPD-18 quyết định.

## 10. Kết quả chạy thật (tập demo 100 protein)

Môi trường: PyTorch 2.5.1+cpu, CPU local (máy 4 CPU, 3,76 GB RAM), seed 0/1/2.
Lệnh: `cd processing && python -m go_head train` rồi `python -m go_head predict`.

| Namespace | Term | Dương train | Cấu hình tốt nhất (hidden, dropout, lr) | Val Fmax (3 seed) | Lệch chuẩn | Seed tốt (epoch) |
| --- | --- | --- | --- | --- | --- | --- |
| MF | 17 | 135 | 256, 0.2, 1e-3 | 0,9091 | 0,0000 | 0 (8) |
| BP | 15 | 62 | 512, 0.5, 1e-3 | 0,3181 | 0,0197 | 1 (31) |
| CC | 20 | 191 | 256, 0.2, 5e-4 | 0,5332 | 0,0798 | 0 (38) |

- Thời gian: train 18,96 giây (MF 5,85 giây, BP 5,25 giây, CC 7,67 giây; phần còn lại là nạp dữ liệu và import PyTorch); predict 0,45 giây. Tổng thời gian chạy thực tế khoảng 24 giây cho train (tính cả khởi động Python).
- Val Fmax so với ngẫu nhiên (trung bình 20 lần điểm ngẫu nhiên): MF 0,197 (tối đa 0,297), BP 0,244 (tối đa 0,533), CC 0,240 (tối đa 0,345). MF và CC cao hơn rõ; **BP chỉ nhẹ hơn ngẫu nhiên** vì val chỉ có 4 dương trên 3 protein, nên không kết luận được. Đây là giới hạn của tập demo 10 protein val, đúng như dự kiến.
- Điểm dự đoán nằm trong 0,317–0,572 (MF 0,464–0,529; BP 0,317–0,572; CC 0,380–0,569). Khoảng điểm hẹp vì dữ liệu ít và nhãn thưa.
- So sánh nhanh với DeepFRI pretrained (PPD-11): tỉ lệ top-1 của head nằm trong top-10 GO của DeepFRI pretrained là MF 0/100, BP 11/100, CC 62/100; điểm lớn nhất trung bình mỗi protein gần như bằng nhau (head 0,506–0,526 so với pretrained 0,510–0,530).
- Đầu ra: `models/go_head/{namespace}/checkpoint.pt`, `metrics.json`, `label_encoder.json`; log `ingestion/data/processed/go_head/{namespace}/grid_results.csv`, `train_seed{0,1,2}.csv`, `metrics.json`; dự đoán `ingestion/data/processed/go_head_predictions/{namespace}/predictions.parquet` (1.700/1.500/2.000 dòng) và `top_terms.csv`.
- Lưu ý môi trường: `pip install --index-url https://download.pytorch.org/whl/cpu torch` lần đầu lấy torch 2.15.0+cpu nhưng bị lỗi nạp `shm.dll` (thiếu DLL phụ thuộc trên Windows này); hạ về `torch==2.5.1` thì chạy được. Requirements ghi `torch>=2.2,<3`; nên cài bản 2.5.1+cpu trước khi chạy train.
- Test: `processing/tests/test_go_head.py` 12 test, pass.

## 11. Cập nhật sau PPD-18: dùng module evaluation chọn checkpoint

- `processing/go_head/metrics.py` giờ chỉ re-export `evaluation.metrics.fmax` (PPD-18). Early stopping, chọn cấu hình grid và chọn seed đều dùng Fmax chuẩn CAFA (precision trung bình trên protein có ít nhất một dự đoán ở ngưỡng `t`, `m(t)`).
- Chạy lại `python -m go_head train` (17,61 giây; MF 4,51, BP 7,13, CC 5,50) và `predict` (0,49 giây) trên cùng dữ liệu, cùng seed 0/1/2:

| Namespace | Term | Cấu hình tốt nhất (hidden, dropout, lr) | Val Fmax lúc chọn (mean ± std) | Seed tốt (epoch) | So với PPD-13 gốc |
| --- | --- | --- | --- | --- | --- |
| MF | 17 | 256, 0.2, 1e-3 | 0,9091 ± 0,0000 | 0 (8) | Không đổi |
| BP | 15 | 256, 0.2, 1e-3 | 0,3413 ± 0,0112 | 1 (8) | Đổi cấu hình (trước 512, 0.5, 1e-3); tăng 0,3181 → 0,3413 |
| CC | 20 | 256, 0.2, 5e-4 | 0,5900 ± 0,0306 | 0 (38) | Cùng cấu hình; tăng 0,5332 → 0,5900 |

- Đánh giá lại bằng `python -m evaluation` (mọi GO term của split, AUPR micro):

| Split | Namespace | Fmax | AUPR | Smin |
| --- | --- | --- | --- | --- |
| test | MF | 0,4888 | 0,3419 | 0,6722 |
| test | BP | 0,1463 | 0,0768 | 1,0000 |
| test | CC | 0,3424 | 0,2615 | 0,9940 |
| val | MF | 0,3221 | 0,2324 | 0,8458 |
| val | BP | 0,1671 | 0,0999 | 0,9908 |
| val | CC | 0,5321 | 0,3034 | 0,7889 |

- Khác biệt với số trước (PR #18): test/val MF và CC không đổi; BP đổi nhẹ vì checkpoint BP là seed 1 của cấu hình mới (AUPR test 0,0774 → 0,0768; val AUPR 0,0921 → 0,0999, Smin 1,0000 → 0,9908, Fmax giữ nguyên).
- Khác biệt giữa hai loại Fmax: Fmax lúc chọn checkpoint chỉ tính trên term của head (≥3 dương train: MF 17, BP 15, CC 20 term), còn PPD-18 tính trên mọi term có nhãn trong split (MF 36/46, BP 57/102, CC 32/42 term). Vì vậy val Fmax lúc chọn (vd MF 0,9091) cao hơn val Fmax của PPD-18 (MF 0,3221). Muốn so sánh công bằng giữa các model phải dùng `python -m evaluation` trên cùng term.
- Test: `processing/tests/test_go_head.py` + `test_evaluation.py` 21 test, pass. `results/metrics.csv`, `results/metrics.md` đã cập nhật.
