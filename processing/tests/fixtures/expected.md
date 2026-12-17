# Ví dụ tính tay cho metric PPD-18

3 protein, 4 term (A, B, C, D). Ngưỡng quét 0 → 1, bước 0,01.

Nhãn dương:
- P1: A, B
- P2: B
- P3: C

Điểm dự đoán:

| Protein | A | B | C | D |
| --- | --- | --- | --- | --- |
| P1 | 0.9 | 0.4 | 0.5 | 0.1 |
| P2 | 0.2 | 0.7 | 0.6 | 0.5 |
| P3 | 0.1 | 0.3 | 0.8 | 0.6 |

## Fmax

Các ngưỡng làm đổi tập dự đoán:

Theo CAFA, precision chỉ lấy trung bình trên protein có ít nhất một term dự đoán ở ngưỡng `t` (`m(t)`); recall lấy trung bình trên cả 3 protein.

| t | Dự đoán | Precision (protein có dự đoán) | Recall (P1, P2, P3) | TB precision | TB recall | F1 |
| --- | --- | --- | --- | --- | --- | --- |
| 0.9 | P1:A | P1: 1 | 1/2, 0, 0 | 1 | 1/6 | 2/7 ≈ 0,2857 |
| 0.8 | P1:A; P3:C | P1: 1, P3: 1 | 1/2, 0, 1 | 1 | 1/2 | 2/3 ≈ 0,6667 |
| 0.61 | P1:A; P2:B; P3:C | 1, 1, 1 | 1/2, 1, 1 | 1 | 5/6 | 10/11 ≈ 0,9091 |
| 0.6 | P1:A; P2:B,C; P3:C,D | 1, 1/2, 1/2 | 1/2, 1, 1 | 2/3 | 5/6 | 20/27 ≈ 0,7407 |
| 0.5 | P1:A,C; P2:B,C,D; P3:C,D | 1/2, 1/3, 1/2 | 1/2, 1, 1 | 4/9 | 5/6 | 40/69 ≈ 0,5797 |
| 0.4 | P1:A,B,C; P2:B,C,D; P3:C,D | 2/3, 1/3, 1/2 | 1, 1, 1 | 1/2 | 1 | 2/3 ≈ 0,6667 |

Ngưỡng 0,61 là ngưỡng nhỏ nhất (trên lưới 0,01) cho tập dự đoán trên: điểm 0,6 của P2:C và P3:D vừa bị loại. Ngưỡng từ 0,7 đến 0,8 cho cùng kết quả, nhưng `fmax` trả ngưỡng nhỏ nhất đạt giá trị lớn nhất. Ngưỡng thấp hơn chỉ thêm term sai, F1 giảm.

**Fmax = 10/11 ≈ 0,909091 tại t = 0,61.**

## Smin

| t | ru | mi | S |
| --- | --- | --- | --- |
| 0.9 | 5/6 | 0 | 5/6 ≈ 0,8333 |
| 0.8 | 1/2 | 0 | 1/2 = 0,5 |
| 0.61 | 1/6 | 0 | 1/6 ≈ 0,1667 |
| 0.6 | 1/6 | 2/3 | sqrt(17)/6 ≈ 0,6872 |
| 0.5 | 1/6 | 4/3 | > 1 |

Tại t = 0,5: dự đoán P1:A,C (C sai), P2:B,C,D (C,D sai), P3:C,D (D sai) → mi = (1+2+1)/3 = 4/3.

**Smin = 1/6 ≈ 0,166667 tại t = 0,61.**

## AUPR

Cặp protein × term, sắp xếp theo điểm giảm dần (T = đúng, F = sai):

0.9 T (P1:A), 0.8 T (P3:C), 0.7 T (P2:B), 0.6 F (P2:C), 0.6 F (P3:D), 0.5 F (P1:C), 0.5 F (P2:D), 0.4 T (P1:B), 0.3 F (P3:B), 0.2 F (P2:A), 0.1 F (P1:D), 0.1 F (P3:A).

4 dương. Các dương ở hạng 1, 2, 3, 8:

**AUPR micro = (1/4) × (1/1 + 2/2 + 3/3 + 4/8) = (1/4) × 3,5 = 7/8 = 0,875.**

Từng protein:
- P1: thứ tự A(0.9, T), C(0.5, F), B(0.4, T), D(0.1, F) → AP = (1 + 2/3)/2 = 5/6.
- P2: B(0.7, T) đứng đầu → AP = 1.
- P3: C(0.8, T) đứng đầu → AP = 1.

**AUPR macro = (5/6 + 1 + 1)/3 = 17/18 ≈ 0,944444.**
