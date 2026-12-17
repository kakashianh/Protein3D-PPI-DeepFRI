# Công thức metric (PPD-18)

Module: `processing/evaluation/metrics.py`, mã metric `ppd18-1.0`.
Nguồn: CAFA paper (Radivojac et al., 2013) và `average_precision_score` của scikit-learn.

Ký hiệu: `n` là số protein trong split có ít nhất một nhãn dương. Protein không có nhãn dương bị loại khỏi mẫu số của cả ba metric và được đếm riêng ở `n_proteins_no_label`. Ma trận nhãn/dự đoán có dạng protein × GO term.

## Fmax

Với mỗi ngưỡng `t` từ 0 đến 1, bước 0,01:

- `precision(t)` = trung bình theo protein của `|P_i(t) ∩ T_i| / |P_i(t)|`, protein không đoán gì thì precision = 0.
- `recall(t)` = trung bình theo protein của `|P_i(t) ∩ T_i| / |T_i|`.
- `Fmax = max_t 2 * precision(t) * recall(t) / (precision(t) + recall(t))`.

Nếu có nhiều `t` cho cùng Fmax, lấy `t` nhỏ nhất (do quét tăng dần, chỉ cập nhật khi `f1 > best`).

## AUPR

- `micro` (mặc định): `average_precision_score` trên toàn bộ cặp protein × term (trải phẳng).
- `macro`: trung bình `average_precision_score` của từng protein có nhãn.

## Smin

Với mỗi ngưỡng `t`:

- `ru(t) = (1/n) * Σ_i |T_i \ P_i(t)| / |T_i|` (recall không đủ / uncovered).
- `mi(t) = (1/n) * Σ_i |P_i(t) \ T_i|` (misinformation).
- `Smin = min_t sqrt(ru(t)^2 + mi(t)^2)`.

## Biên

- Không có protein có nhãn (hoặc không có term): trả `nan`, phát `warnings.warn`, không crash.
- Input phải là ma trận 2D cùng kích thước; điểm phải hữu hạn.
- Chưa áp dụng lan truyền ontology (true path rule). Nhãn dùng dòng `is_negative=False`.

## Ví dụ tính tay

`processing/tests/fixtures/expected.md` ghi ví dụ 3 protein, 4 term với kết quả tính tay: Fmax = 10/11 ≈ 0,909091 tại t = 0,61; AUPR micro = 0,875; AUPR macro = 17/18 ≈ 0,944444; Smin = 1/6 ≈ 0,166667 tại t = 0,61. (Lưới ngưỡng là 0,61 vì điểm 0,6 vừa bị loại; `fmax`/`smin` trả ngưỡng nhỏ nhất đạt giá trị tốt nhất.)
