# Cụm Leiden trên đồ thị PPI (PPD-17)

Tài liệu ghi tiêu chí cụm bất thường, kết quả demo và giới hạn của PPD-17.

## Dữ liệu và cách chạy

- Đồ thị: `graph/exports/v1.0-demo100-MF/` (PPD-15), 88 protein có embedding, 17 cạnh vô hướng, 69 protein bậc 0 (không có cạnh).
- Gene name: `ingestion/data/interim/proteins/` (PPD-6), đủ gene name cho 88/88 protein.
- Nhãn GO thật: `ingestion/data/processed/splits/go_annotations_filtered.parquet` (bỏ `is_negative = True`, lọc theo `namespace` của export) dùng cho `top_go_terms`.
- Gene bệnh: `ingestion/data/interim/disease/en_product6.xml` (Orphanet gene-disorder, tải từ https://www.orphadata.com/data/xml/en_product6.xml) và `mim2gene.txt` (https://www.omim.org/static/omim/data/mim2gene.txt). Hai file nằm trong `ingestion/data/` nên không commit; xem `analysis/README.md` để tải lại.
- Chạy lại:
  ```bash
  ingestion/.venv/Scripts/python.exe -m analysis
  ```
  Mất khoảng 12 giây.

## Trọng số cạnh

`cosine = (raw_cosine + 1) / 2`, `score_norm` lấy từ `edge_attr` của PPD-15 (`(score - 700) / 299`), `weight = alpha * cosine + (1 - alpha) * score_norm`, mặc định `alpha = 0.5`.

- Kiểm tra: cosine trong `[0.8191, 1.0]` (trước chuẩn hóa), `score_norm` trong `[0, 1]`, `weight` trong `[0.4250, 0.9983]`, không NaN.

## Cài đặt Leiden và Louvain

- Leiden: `leidenalg` với `RBConfigurationVertexPartition(weights="weight", resolution_parameter=1.0)`, `n_iterations=-1`, seed chạy từ 0 đến 9 (`n_runs=10`), chọn partition có modularity cao nhất.
- Louvain: `community_louvain.best_partition` (NetworkX), cùng trọng số và resolution=1.0, seed 0; modularity tính bằng `RBConfigurationVertexPartition` của Leiden để cùng công thức.
- Kết quả demo: cả 10 lần Leiden đều cho cùng partition (`unique_partitions = 1`), 75 cụm, modularity 0.579585. Louvain cũng 75 cụm, modularity 0.579585.
- Thử `alpha = 0, 0.5, 1`: cả Leiden và Louvain đều cho cùng partition (75 cụm, 6 cụm không đơn lẻ, modularity 0.579585). Bảng: `results/leiden_comparison.csv` và `.md`.

## Thống kê cụm demo

- 88 protein thành 75 cụm: 6 cụm kích thước ≥ 2 và 69 cụm kích thước 1 (đúng bằng 69 node bậc 0).
- Cụm nhỏ (< 3 protein): 72 cụm (69 đơn lẻ + 3 cụm kích thước 2). Các cụm này vẫn có trong `clusters.parquet` và được đếm riêng (`n_small_clusters = 72`), không bao giờ bị đánh dấu bất thường.
- 6 cụm không đơn lẻ:

| cluster_id | size | density | n_disease_genes | disease_ratio | gene |
| --- | --- | --- | --- | --- | --- |
| 0 | 6 | 0.3333 | 3 | 0.50 | TP53, CDK9, TFAM, CASP8, RTF1, BAG5 |
| 1 | 4 | 0.6667 | 1 | 0.25 | RPL10, RPS5, LTV1, PNO1 |
| 2 | 3 | 0.6667 | 0 | 0.00 | GNL1, NSUN6, NOC2L |
| 3 | 2 | 1.0000 | 0 | 0.00 | TIMM23, TOMM70 |
| 4 | 2 | 1.0000 | 1 | 0.50 | GSTA1, GSTM3 |
| 5 | 2 | 1.0000 | 2 | 1.00 | ADK, PDE1C |

- Biểu đồ phân bố kích thước cụm: `docs/cluster_size_distribution.png`.

## Tiêu chí cụm bất thường

1. `size >= 10` và `disease_ratio >= 0.3`, hoặc
2. `size >= 2`, `density < p10` (phân vị 10 của density trên các cụm `size >= 2`) và `n_disease_genes >= 3`, hoặc
3. `>= 5` protein trong cụm là gene bệnh và cùng một mã bệnh (`ORPHA:...`).

`density = 2E / (n(n-1))`, đếm cạnh nội cụm trong đồ thị không trọng số; cụm kích thước 1 có density 0. Cụm kích thước < 3 báo cáo riêng và không bao giờ bất thường. Code: `detect_abnormal()` trong `analysis/leiden.py`.

Khác với đề xuất ban đầu trong plan:
- Orphanet `en_product4.xml` là file phenotype HPO, không có cặp gene-bệnh; dùng `en_product6.xml` (Disorder-Gene associations) thay thế.
- `mim2gene.txt` chỉ map gene → MIM entry, không phải bảng gene-phenotype (chính file ghi rõ). Vì vậy gene bệnh lấy từ Orphanet; MIM entry của OMIM gắn thêm để tham chiếu. Không lấy mọi gene có MIM entry làm gene bệnh (sẽ đánh dấu 85/88 protein).
- Không có bảng nhóm bệnh OMIM công khai đi kèm `mim2gene`; tiêu chí 3 dùng "cùng một mã bệnh" từ Orphanet.

## Kết quả đối chiếu gene bệnh

- Orphanet `en_product6.xml`: 4.271 bệnh, 4.648 gene, 8.547 liên kết gene-bệnh; 4.611 gene có MIM entry trong `mim2gene.txt`.
- Trong 88 protein demo, map được **26 gene bệnh** theo gene symbol (0 protein thiếu gene name). `has_disease_gene = True` cho 26 protein này; các protein còn lại là `False`. Map chỉ khớp gene symbol chính xác, không dùng alias.

## Cụm bất thường và kiểm tra thủ công

Có **1 cụm bất thường**: cụm 0.

- `size = 6`, `density = 0.3333` thấp hơn `p10 = 0.5000` (p10 tính trên 6 cụm có `size >= 2`), có 3 gene bệnh (TP53, CASP8, BAG5) nên thỏa tiêu chí 2.
- Lý do ghi trong `cluster_stats.parquet` / `abnormal_clusters.csv`: `density=0.3333<p10=0.5000 và n_disease_genes=3>=3`.
- Kiểm tra thủ công 6 cụm không đơn lẻ:
  - Cụm 0 là cụm quanh TP53: TP53 nối với CDK9, TFAM, CASP8, RTF1, BAG5; 3/6 protein là gene bệnh (TP53, CASP8, BAG5); `size = 6 < 10` nên không thỏa tiêu chí 1; không có 5 gene cùng một bệnh nên không thỏa tiêu chí 3. Cụm có TP53 làm trung tâm nên density thấp là hợp lý về mặt sinh học, nhưng vẫn được gắn cờ theo tiêu chí 2 đã chốt.
  - Cụm 1 gồm RPL10, RPS5, LTV1, PNO1 (liên quan ribosome/ribosome biogenesis), chỉ 1 gene bệnh (RPL10), density 0.6667.
  - Cụm 2 gồm GNL1, NSUN6, NOC2L, không có gene bệnh, density 0.6667.
  - Cụm 3 (TIMM23, TOMM70) không có gene bệnh, density 1.0.
  - Cụm 4 (GSTA1, GSTM3) có 1 gene bệnh (GSTM3), density 1.0.
  - Cụm 5 (ADK, PDE1C) có 2 gene bệnh, density 1.0, `size = 2 < 3` nên là cụm nhỏ báo cáo riêng, không bất thường.
- Danh sách cụm bất thường: `ingestion/data/processed/clusters/abnormal_clusters.csv` (có 1 dòng; nếu không có cụm nào thì file vẫn có header).

## Giới hạn

- Đồ thị demo chỉ có 88/100 protein, 17 cạnh, 69 node bậc 0; 69 cụm đơn lẻ chỉ là hệ quả của đồ thị thưa, không có ý nghĩa sinh học.
- Kết quả chỉ chứng minh pipeline chạy đúng trên dữ liệu demo; chưa đủ để kết luận về cụm bệnh hay độ ổn định trên mạng PPI đầy đủ.
- `alpha = 0, 0.5, 1` cho cùng partition vì cấu trúc liên thông của 17 cạnh quá rõ (các cụm gần như tách biệt); chưa kiểm tra được ảnh hưởng của trọng số trên đồ thị dày.
