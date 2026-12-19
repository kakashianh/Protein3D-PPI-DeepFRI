# PPD-19 — Đóng góp của nhánh cấu trúc và nhánh PPI

Nguồn: `experiments/ablation/results/metrics.csv` (mean trên các seed, chỉ số của PPD-18).

## 1. Cấu hình

| Mã | Tên | Feature | Model |
| --- | --- | --- | --- |
| A | sequence-only | ESM-2 8M embedding (mean pool) | MLP 2 lớp |
| B | structure-only | DeepFRI embedding | GO head của PPD-13 |
| C | ppi-only | node2vec trên PPI | MLP 2 lớp |
| D | fusion | DeepFRI embedding + PPI (GraphSAGE) | GraphSAGE của PPD-16 |

## 2. Đóng góp từng nhánh (chênh lệch của mean)

- Nhánh PPI: `D - B` (fusion trừ structure-only).
- Nhánh cấu trúc: `B - A` (structure-only trừ sequence-only).

| Namespace | Split | PPI (D − B): Fmax | PPI (D − B): AUPR | Cấu trúc (B − A): Fmax | Cấu trúc (B − A): AUPR |
| --- | --- | --- | --- | --- | --- |
| MF | val | +0.0195 | +0.0037 | +0.0000 | +0.0019 |
| MF | test | +0.0834 | +0.0162 | +0.0530 | +0.0114 |
| BP | val | -0.0025 | -0.0047 | -0.0016 | +0.0015 |
| BP | test | +0.0106 | -0.0019 | -0.0057 | +0.0013 |
| CC | val | -0.0033 | +0.0044 | +0.0016 | +0.0632 |
| CC | test | -0.1155 | -0.0376 | -0.0262 | -0.0093 |

## 3. Chọn cấu hình cho PPD-20

Quy tắc: lấy mean Fmax trên val, trung bình 3 namespace; không dùng test để chọn.

| Cấu hình | Tên | Val Fmax trung bình | Val AUPR trung bình |
| --- | --- | --- | --- |
| A | sequence-only | 0.2778 | 0.1284 |
| B | structure-only | 0.2777 | 0.1506 |
| C | ppi-only | 0.2732 | 0.1121 |
| D | fusion | 0.2823 | 0.1517 |

Chọn **D** cho PPD-20 (mean val Fmax = 0.2823, mean val AUPR = 0.1517).

## 4. Kết luận

- MF (test): PPI `D - B` Fmax +0.0834, AUPR +0.0162; cấu trúc `B - A` Fmax +0.0530, AUPR +0.0114.
- BP (test): PPI `D - B` Fmax +0.0106, AUPR -0.0019; cấu trúc `B - A` Fmax -0.0057, AUPR +0.0013.
- CC (test): PPI `D - B` Fmax -0.1155, AUPR -0.0376; cấu trúc `B - A` Fmax -0.0262, AUPR -0.0093.

## 5. Giới hạn

- Tập demo 100 protein, một split duy nhất của PPD-9, nên chênh lệch nhỏ không đủ kết luận khoa học.
- Cả 4 cấu hình chỉ so trên 88 protein có trong đồ thị export (70 train / 10 val / 8 test) và cùng tập GO term.
- Đồ thị demo rất thưa: 17 cạnh vô hướng, 69 node bậc 0; node bậc 0 có vector node2vec bằng 0.
- Cấu hình A và B chọn siêu tham số trên 10 protein val (cùng 10 protein val với C/D); C và D chỉ có 70 protein train.
- ESM-2 dùng bản nhỏ 8M (320 chiều); PPI-only dùng node2vec cổ điển (p = q = 1) học bằng skip-gram.
- Fmax/AUPR/Smin tính bằng module PPD-18; AUPR micro; Fmax lúc chọn checkpoint chỉ tính trên term của model (khác với số báo cáo ở đây).
- Chênh lệch trong mục 2 là hiệu của mean; không có khoảng tin cậy do chỉ 3 seed.
