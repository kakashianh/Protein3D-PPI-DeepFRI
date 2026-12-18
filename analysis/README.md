# PPD-17 — Leiden clustering trên đồ thị PPI

Phát hiện cụm protein bằng Leiden (RBConfiguration, có trọng số), so sánh với Louvain, thống kê cụm và đối chiếu gene bệnh từ Orphanet/OMIM.

## Dữ liệu vào

- `graph/exports/v1.0-demo100-MF/` (PPD-15): `ppi_graph.pt`, `node_index.parquet`, `meta.json`.
- `ingestion/data/interim/proteins/` (PPD-6): `uniprot_id`, `gene_name`.
- `ingestion/data/processed/splits/go_annotations_filtered.parquet` (PPD-9): nhãn GO thật (bỏ `is_negative = True`), lọc theo `namespace` của export, cho `top_go_terms`.
- `ingestion/data/interim/disease/en_product6.xml` (Orphanet gene-disorder associations) và `mim2gene.txt` (OMIM gene mapping). Không commit vì nằm trong `ingestion/data/`.
  - Tải lại:
    ```bash
    mkdir -p ingestion/data/interim/disease
    curl -L -o ingestion/data/interim/disease/en_product6.xml https://www.orphadata.com/data/xml/en_product6.xml
    curl -L -o ingestion/data/interim/disease/mim2gene.txt https://www.omim.org/static/omim/data/mim2gene.txt
    ```
  - `mim2gene.txt` chỉ map gene → MIM entry, không phải bảng phenotype. Vì vậy gene bệnh được xác định từ `en_product6.xml` (Orphanet); MIM entry của OMIM chỉ gắn thêm để tham chiếu. File Orphanet `en_product4.xml` là phenotype HPO, không có cặp gene-bệnh.
  - Map theo gene symbol chính xác (chuẩn hóa chữ hoa), không dùng alias.

## Cách chạy

```bash
ingestion/.venv/Scripts/python.exe -m analysis
```

Tùy chọn: `--version`, `--namespace`, `--alpha`, `--resolution`, `--seed`, `--n-runs`, `--alphas 0,0.5,1`, hoặc sửa `analysis/config.yaml`. Chạy từ thư mục gốc repo.

## Trọng số cạnh

- Cosine embedding chuẩn hóa: `cosine = (raw_cosine + 1) / 2` trong `[0, 1]`.
- `score_norm` lấy từ `edge_attr` của PPD-15: `(STRING score - 700) / 299`, trong `[0, 1]`.
- `weight = alpha * cosine + (1 - alpha) * score_norm`, mặc định `alpha = 0.5`.
- Kiểm tra: mọi trọng số hữu hạn và trong `[0, 1]`.

## Thuật toán

- Leiden: `leidenalg.find_partition` với `RBConfigurationVertexPartition(weights="weight", resolution_parameter=resolution)`, `n_iterations=-1`, chạy `n_runs` seed liên tiếp từ `seed`, chọn partition có modularity cao nhất.
- Louvain: `community_louvain.best_partition` (NetworkX) với cùng trọng số, cùng resolution; modularity tính bằng `RBConfigurationVertexPartition` của Leiden để so sánh cùng công thức.
- Node bậc 0 (không có cạnh) thành cụm kích thước 1. Cụm nhỏ (< `min_cluster_size`, mặc định 3) vẫn có trong bảng, được đếm riêng (`n_small_clusters`) và không bao giờ là cụm bất thường.

## Tiêu chí cụm bất thường

1. `size >= 10` và `disease_ratio >= 0.3`, hoặc
2. `size >= 2`, `density < p10` của các cụm có `size >= 2`, và `n_disease_genes >= 3`, hoặc
3. `>= 5` protein trong cụm là gene bệnh và cùng một mã bệnh (`ORPHA:...`). Không có bảng nhóm bệnh OMIM công khai đi kèm `mim2gene`, nên nhóm bệnh dùng mã bệnh chung từ Orphanet.

`density = 2E / (n(n-1))` (không trọng số, cạnh nội cụm); cụm kích thước 1 có density 0.

## Đầu ra

- `ingestion/data/processed/clusters/edge_weight.parquet`: `protein_a, protein_b, cosine, score_norm, weight`.
- `ingestion/data/processed/clusters/clusters.parquet`: `cluster_id, uniprot_id, gene_name, size_cluster, degree, has_disease_gene`.
- `ingestion/data/processed/clusters/cluster_stats.parquet`: `cluster_id, size, density, n_disease_genes, disease_ratio, top_go_terms, is_abnormal, reason`.
- `ingestion/data/processed/clusters/abnormal_clusters.csv`: cụm bất thường kèm gene, gene bệnh, lý do.
- `ingestion/data/processed/clusters/metadata.json`: alpha, resolution, seed, modularity, thống kê, tiêu chí.
- `results/leiden_comparison.csv`, `.md`: so sánh Leiden và Louvain cho `alpha = 0, 0.5, 1`.
- `docs/cluster_size_distribution.png`: biểu đồ phân bố kích thước cụm.
- `docs/clusters.md`: tiêu chí và kết quả demo.

## Kiểm thử

```bash
cd processing
../ingestion/.venv/Scripts/python.exe -m pytest tests/test_leiden.py -q -W ignore
```
