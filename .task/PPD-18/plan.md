# PPD-18 — Module đánh giá Fmax, AUPR, Smin theo chuẩn CAFA

**Epic:** PPD-4 (Evaluation & Serving) · **Nhãn:** `evaluation` · **Trạng thái:** Done
**Bàn giao cho:** [PPD-13](../PPD-13/plan.md), [PPD-16](../PPD-16/plan.md), [PPD-19](../PPD-19/plan.md)

## 1. Mục tiêu

Cài đặt module tính Fmax, AUPR và Smin theo chuẩn CAFA, tính riêng cho từng namespace (MF, BP, CC). Module này là nguồn metric duy nhất cho mọi so sánh trong dự án.

## 2. Phạm vi

### Trong phạm vi
- Hàm tính Fmax, AUPR, Smin từ điểm dự đoán và nhãn thật.
- Unit test với ví dụ tính tay.
- Xuất kết quả ra bảng CSV.
- Hỗ trợ tính theo split và theo namespace.

### Ngoài phạm vi
- Sinh điểm dự đoán → [PPD-13](../PPD-13/plan.md), [PPD-16](../PPD-16/plan.md).
- Bảng ablation → [PPD-19](../PPD-19/plan.md).
- Chuẩn bị nhãn → [PPD-9](../PPD-9/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-9](../PPD-9/plan.md) | Đi trước | `splits`, `go_annotations_filtered` (nhãn thật) |
| [PPD-13](../PPD-13/plan.md) | Đi sau | Dùng module để chọn checkpoint theo val Fmax |
| [PPD-16](../PPD-16/plan.md) | Đi sau | Dùng module để báo cáo Fmax/AUPR trên test |
| [PPD-19](../PPD-19/plan.md) | Đi sau | Dùng module cho cả 4 cấu hình ablation |
| [PPD-20](../PPD-20/plan.md) | Tham chiếu | Điểm GO trả về API phải cùng thang đo |

## 4. Thiết kế

### 4.1 Định nghĩa metric
- **Fmax**: quét ngưỡng `t` từ 0 đến 1 (bước 0.01), tính precision và recall trung bình theo protein, lấy `max_t (2PR/(P+R))`.
- **AUPR**: diện tích dưới đường precision-recall, dùng `average_precision_score` của scikit-learn (micro hoặc macro, ghi rõ).
- **Smin**: `min_t sqrt(ru(t)^2 + mi(t)^2)` với `ru` là recall không đủ (uncovered), `mi` là misinformation — theo công thức CAFA.
- Tính riêng MF, BP, CC; không gộp namespace.

### 4.2 Giao diện
```python
evaluate(pred_df, label_df, namespace, split="test") -> dict
# {"fmax": float, "aupr": float, "smin": float, "n_proteins": int, "n_terms": int,
#  "threshold_fmax": float}
```

### 4.3 Định dạng input
- `pred_df`: `uniprot_id`, `go_id`, `score`.
- `label_df`: `uniprot_id`, `go_id`, `namespace` (chỉ nhãn dương).
- Protein không có nhãn dương: báo cáo riêng, không đưa vào mẫu số nếu theo chuẩn CAFA.

## 5. Các bước triển khai

### Step 1 — Chuẩn bị ví dụ tính tay
- [x] Tạo bộ dữ liệu nhỏ 3 protein, 4 GO term, điểm cụ thể.
- [x] Tính tay Fmax, AUPR, Smin và ghi vào `tests/fixtures/expected.md`.
- [x] Ghi công thức và nguồn tham chiếu vào `docs/metrics.md`.
- [x] Xác nhận cách xử lý protein không có nhãn.

### Step 2 — Cài đặt metric
- [x] Tạo `evaluation/metrics.py` với `fmax`, `aupr`, `smin`.
- [x] Không dùng vòng lặp chậm; vector hóa bằng NumPy.
- [x] Hỗ trợ `micro`/`macro` cho AUPR, mặc định theo CAFA.
- [x] Xử lý trường hợp chia cho 0 (không có nhãn dương, không có dự đoán).

### Step 3 — Ghép với dữ liệu dự án
- [x] Hàm `load_labels(namespace)` đọc từ `go_annotations_filtered`.
- [x] Hàm `load_predictions(path, model_version)`.
- [x] Join theo `uniprot_id`, kiểm tra protein thiếu nhãn hoặc thiếu dự đoán.
- [x] Lọc theo `split` từ bảng `splits`.

### Step 4 — Xuất báo cáo
- [x] CLI: `python -m evaluation --pred ... --split test --out results/metrics.csv`.
- [x] CSV có cột: model, namespace, split, fmax, aupr, smin, n_proteins, timestamp.
- [x] Thêm script dựng bảng markdown từ CSV cho báo cáo.
- [x] Ghi log version dữ liệu và metric.

### Step 5 — Kiểm thử
- [x] So khớp với ví dụ tính tay (sai số < 1e-6).
- [x] Test với dự đoán hoàn hảo: Fmax = 1, AUPR = 1, Smin = 0.
- [x] Test với dự đoán ngẫu nhiên: giá trị thấp.
- [x] Test dữ liệu rỗng: trả `nan` kèm cảnh báo, không crash.

## 6. Kiểm thử và kiểm chứng

- Kết quả khớp ví dụ tính tay.
- Kết quả khớp với script CAFA chính thức (nếu có) trên cùng input. → Không có script CAFA chính thức trong môi trường; đối chiếu bằng ví dụ tính tay và `sklearn.metrics.average_precision_score`.
- Cùng input, cùng metric → cùng output qua nhiều lần chạy.

## 7. Định nghĩa hoàn thành (DoD)

- [x] Ba metric chạy đúng theo chuẩn CAFA, có unit test.
- [x] Kết quả xuất ra CSV.
- [x] Có tài liệu công thức và cách xử lý biên.
- [x] [PPD-13](../PPD-13/plan.md), [PPD-16](../PPD-16/plan.md), [PPD-19](../PPD-19/plan.md) dùng được module này.

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Hiểu sai công thức CAFA | Số liệu sai | Đối chiếu ví dụ tính tay và script chính thức |
| Nhãn thiếu do lọc | Metric không so sánh được | Ghi rõ phiên bản nhãn |
| NaN khi chia 0 | Báo cáo lỗi | Xử lý biên, test rỗng |
| Khác biệt micro/macro | So sánh lệch | Chốt một chế độ, ghi trong tài liệu |

## 9. Câu hỏi mở

- Dùng AUPR micro hay macro?
- Có áp dụng lan truyền ontology (true path rule) trước khi tính metric không?


## 10. Kết quả thực hiện (PPD-18)

- Code: `processing/evaluation/` gồm `metrics.py` (`fmax`, `aupr`, `smin`, `evaluate_matrices`, mã metric `ppd18-1.0`), `evaluate.py` (`load_labels`, `load_predictions`, `evaluate`), `cli.py`, `__main__.py`.
- Tài liệu: `docs/metrics.md`; ví dụ tính tay: `processing/tests/fixtures/expected.md`; test: `processing/tests/test_evaluation.py` (9 test, pass).
- Chọn mặc định: AUPR **micro** (trải phẳng protein × term); không lan truyền ontology (true path rule). Protein không có nhãn dương bị loại khỏi cả ba metric và đếm ở `n_proteins_no_label`.
- Ghi chú ngưỡng: `fmax`/`smin` trả ngưỡng nhỏ nhất trên lưới 0,01 đạt giá trị tốt nhất.
- Theo đúng CAFA: precision của Fmax lấy trung bình trên các protein có ít nhất một term dự đoán ở ngưỡng `t` (`m(t)`); recall lấy trung bình trên `n` protein có nhãn. Ngưỡng không có dự đoán nào bị bỏ qua. Smin: `ru = 1 - recall`, `mi` là trung bình số term dự đoán sai mỗi protein.
- Kiểm tra split: `splits` phải là train/val/test, báo lỗi nếu một protein ở 2 split hoặc có nhiều `model_version` trong cùng lần tính. Nhãn âm (`is_negative=True`) bị loại ngay cả khi truyền bảng nhãn gốc vào `evaluate`.
- Thêm `scikit-learn>=1.4,<2` vào `processing/requirements.txt` (bản cài: 1.10.0).
- Lệnh chạy: `cd processing && python -m evaluation --pred ../ingestion/data/processed/go_head_predictions --split test --out ../results/metrics.csv --markdown-out ../results/metrics.md` (thêm `--split val` cho val).
- Kết quả trên dự đoán `go_head-mlp-0.1` (PPD-13), AUPR micro:

| Split | Namespace | Fmax | Ngưỡng Fmax | AUPR (micro) | Smin | Ngưỡng Smin | Số protein | Số protein không nhãn | Số term |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| test | MF | 0,4888 | 0,51 | 0,3419 | 0,6722 | 0,51 | 9 | 1 | 36 |
| test | BP | 0,1463 | 0,00 | 0,0774 | 1,0000 | 0,53 | 10 | 0 | 57 |
| test | CC | 0,3424 | 0,50 | 0,2615 | 0,9940 | 0,52 | 10 | 0 | 32 |
| val | MF | 0,3221 | 0,52 | 0,2324 | 0,8458 | 0,52 | 10 | 0 | 46 |
| val | BP | 0,1671 | 0,00 | 0,0921 | 1,0000 | 0,53 | 10 | 0 | 102 |
| val | CC | 0,5321 | 0,51 | 0,3034 | 0,7889 | 0,51 | 10 | 0 | 42 |

- AUPR macro trên test: MF 0,4241; BP 0,0820; CC 0,3831. Số liệu không đổi sau khi sửa Fmax sang đúng CAFA (`m(t)`).
- Lưu ý: Fmax ở đây dùng toàn bộ GO term có nhãn trong split, khác PPD-13 (PPD-13 chỉ dùng term có ≥3 dương trong train), nên val Fmax không trùng số PPD-13 (MF 0,322 so với 0,909). BP rất thấp (Fmax 0,146, AUPR 0,077) vì mô hình gần như dự đoán ngẫu nhiên trên BP, giống nhận xét ở PPD-13. Kết quả test chỉ để theo dõi, không dùng chọn model.
- Đầu ra: `results/metrics.csv`, `results/metrics.md`.
- Chưa refactor PPD-13 dùng module này (để tối thiểu thay đổi); PPD-16/PPD-19 dùng được ngay qua `from evaluation import evaluate`.

## 11. Ghi chú sau review: `go_head` dùng module này

- `processing/go_head/metrics.py` đã chuyển sang re-export `evaluation.metrics.fmax`; chọn checkpoint theo val Fmax dùng cùng công thức CAFA (xem mục 11 của [PPD-13](../PPD-13/plan.md)).
- Khác biệt với số ở mục 10 (tính trước khi đổi): test/val MF, CC giữ nguyên; BP đổi nhẹ do chọn lại checkpoint (AUPR test BP 0,0768 thay vì 0,0774; val AUPR 0,0999 thay vì 0,0921; val Smin 0,9908 thay vì 1,0000). `results/metrics.csv`, `results/metrics.md` đã ghi số mới.
- Khác biệt giữa Fmax lúc chọn checkpoint và Fmax ở đây: lúc chọn chỉ có term của head (≥3 dương train); ở đây dùng mọi term có nhãn trong split. PPD-16/PPD-19 phải báo cáo bằng `python -m evaluation`, không dùng số val Fmax lúc train để so sánh model.
