# PPD-19 — Bảng ablation: sequence / structure / PPI / fusion

Nguồn: `experiments/ablation/results/metrics.csv`. Mỗi ô là mean ± std trên các seed.
Metric chuẩn CAFA (PPD-18), AUPR micro, cùng tập protein và cùng tập GO term cho cả 4 cấu hình.
Chỉ dùng val để chọn siêu tham số và chọn cấu hình; test ghi sau khi chọn.

| Cấu hình | Tên | Namespace | Split | Fmax | AUPR | Smin | Số protein | Số GO term |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A | sequence-only | MF | val | 0.3221 ± 0.0000 | 0.1717 ± 0.0102 | 0.8593 ± 0.0191 | 10 | 231 |
| A | sequence-only | MF | test | 0.4457 ± 0.0463 | 0.2761 ± 0.0236 | 0.7094 ± 0.0369 | 8 | 231 |
| B | structure-only | MF | val | 0.3221 ± 0.0000 | 0.1736 ± 0.0059 | 0.8458 ± 0.0000 | 10 | 231 |
| B | structure-only | MF | test | 0.4987 ± 0.0163 | 0.2875 ± 0.0191 | 0.6742 ± 0.0000 | 8 | 231 |
| C | ppi-only | MF | val | 0.3431 ± 0.0008 | 0.1079 ± 0.0076 | 0.9958 ± 0.0059 | 10 | 231 |
| C | ppi-only | MF | test | 0.5299 ± 0.0265 | 0.1827 ± 0.0207 | 0.8921 ± 0.0553 | 8 | 231 |
| D | fusion | MF | val | 0.3416 ± 0.0037 | 0.1773 ± 0.0188 | 0.8359 ± 0.0074 | 10 | 231 |
| D | fusion | MF | test | 0.5821 ± 0.0431 | 0.3037 ± 0.0221 | 0.6130 ± 0.0499 | 8 | 231 |
| A | sequence-only | BP | val | 0.0504 ± 0.0107 | 0.0270 ± 0.0053 | 1.0000 ± 0.0000 | 10 | 476 |
| A | sequence-only | BP | test | 0.0513 ± 0.0033 | 0.0137 ± 0.0007 | 1.0000 ± 0.0000 | 8 | 476 |
| B | structure-only | BP | val | 0.0487 ± 0.0027 | 0.0285 ± 0.0020 | 0.9969 ± 0.0043 | 10 | 476 |
| B | structure-only | BP | test | 0.0456 ± 0.0025 | 0.0150 ± 0.0023 | 1.0000 ± 0.0000 | 8 | 476 |
| C | ppi-only | BP | val | 0.0458 ± 0.0055 | 0.0211 ± 0.0002 | 1.0000 ± 0.0000 | 10 | 476 |
| C | ppi-only | BP | test | 0.0481 ± 0.0063 | 0.0134 ± 0.0004 | 1.0000 ± 0.0000 | 8 | 476 |
| D | fusion | BP | val | 0.0463 ± 0.0030 | 0.0238 ± 0.0009 | 1.0000 ± 0.0000 | 10 | 476 |
| D | fusion | BP | test | 0.0562 ± 0.0069 | 0.0131 ± 0.0007 | 1.0000 ± 0.0000 | 8 | 476 |
| A | sequence-only | CC | val | 0.4608 ± 0.0439 | 0.1864 ± 0.0098 | 0.8833 ± 0.0000 | 10 | 141 |
| A | sequence-only | CC | test | 0.4290 ± 0.0231 | 0.2673 ± 0.0454 | 0.9701 ± 0.0306 | 8 | 141 |
| B | structure-only | CC | val | 0.4624 ± 0.0545 | 0.2496 ± 0.0112 | 0.8253 ± 0.0514 | 10 | 141 |
| B | structure-only | CC | test | 0.4029 ± 0.0219 | 0.2580 ± 0.0123 | 0.9459 ± 0.0002 | 8 | 141 |
| C | ppi-only | CC | val | 0.4306 ± 0.0000 | 0.2072 ± 0.0038 | 0.9520 ± 0.0036 | 10 | 141 |
| C | ppi-only | CC | test | 0.3323 ± 0.0056 | 0.2395 ± 0.0063 | 0.9272 ± 0.0000 | 8 | 141 |
| D | fusion | CC | val | 0.4591 ± 0.0088 | 0.2540 ± 0.0122 | 0.9127 ± 0.0055 | 10 | 141 |
| D | fusion | CC | test | 0.2873 ± 0.0182 | 0.2204 ± 0.0143 | 0.9759 ± 0.0006 | 8 | 141 |
