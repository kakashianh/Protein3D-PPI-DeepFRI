# Cập nhật đồ thị PPI cho huấn luyện (PPD-15)

Tài liệu này mô tả cách export đồ thị PPI từ JanusGraph sang PyTorch Geometric (`Data`) và cách làm lại khi PPI hoặc embedding thay đổi.

## Khi nào cần export lại

- PPI thay đổi: nạp lại `ppi_edges` vào JanusGraph (PPD-14).
- Embedding DeepFRI thay đổi: chạy lại PPD-11 cho namespace cần dùng.
- `splits.parquet` hoặc nhãn GO thay đổi.
- Đổi `namespace` (MF, BP, CC).

## Các bước cập nhật

1. Khởi động JanusGraph và chờ sẵn sàng:

```bash
docker compose --profile graph up -d janusgraph
python -m graph.wait --timeout 120
```

2. Nếu PPI thay đổi, nạp lại đồ thị (chạy lại an toàn, bỏ qua cạnh đã có):

```bash
python -m graph.schema
python -m graph.load_ppi
```

3. Export đồ thị sang PyTorch Geometric. Chạy từ thư mục gốc repo, dùng `ingestion/.venv`:

```bash
ingestion/.venv/Scripts/python.exe -m graph_build.export \
  --version v1.0-demo100 --namespace MF
```

Tùy chọn:

| Cờ | Mặc định | Ghi chú |
| --- | --- | --- |
| `--version` | `v1.0-demo100` | Tên thư mục export; mỗi version một thư mục riêng |
| `--namespace` | `MF` | Chọn embedding MF, BP hoặc CC |
| `--exports-dir` | `graph/exports` | Thư mục gốc chứa các version |
| `--embeddings` | `ingestion/data/processed/deepfri_batch/embeddings` | Bảng embedding PPD-11 |
| `--splits` | `ingestion/data/processed/splits/splits.parquet` | Bảng split PPD-9 |
| `--labels` | `ingestion/data/processed/splits/go_annotations_filtered.parquet` | Nhãn GO PPD-9 |
| `--url` | biến `JANUSGRAPH_URL` | Địa chỉ Gremlin Server |

Ví dụ export cả ba namespace cho PPD-16:

```bash
for ns in MF BP CC; do
  ingestion/.venv/Scripts/python.exe -m graph_build.export --version v1.0-demo100-$ns --namespace $ns
done
```

4. Kiểm tra nhanh file export:

```bash
ingestion/.venv/Scripts/python.exe -c "
import torch
data = torch.load('graph/exports/v1.0-demo100/ppi_graph.pt', weights_only=False)
print(data)
"
```

## Đầu ra

```
graph/exports/{version}/
  ppi_graph.pt            # torch_geometric.data.Data
  node_index.parquet      # uniprot_id, node_idx, split, in_mvp
  meta.json               # số node/cạnh, version, danh sách GO term, thời gian
  missing_embeddings.txt  # UniProt ID bị loại vì thiếu embedding
```

`graph/exports/` không commit vào git; chạy lại lệnh export để tạo.

Nội dung `Data`:

| Thuộc tính | Kiểu | Ghi chú |
| --- | --- | --- |
| `x` | float32 `[N, D]` | Embedding DeepFRI của namespace đã chọn, D = 1536 |
| `edge_index` | int64 `[2, E]` | Cả hai chiều, sắp theo `(src, dst)` |
| `edge_attr` | float32 `[E, 1]` | `score` chuẩn hóa `(score - 700) / 299`, cắt về `[0, 1]` |
| `y` | float32 `[N, C]` | Multihot GO term dương của namespace; `C = 0` nếu không có nhãn |
| `train_mask`, `val_mask`, `test_mask` | bool `[N]` | Lấy từ `splits.parquet`, không chồng lấn |

`meta.json` có `go_terms` đúng thứ tự cột của `y`.

Quy tắc export:

- Chỉ giữ node có embedding; node thiếu embedding bị loại, ghi vào `missing_embeddings.txt`.
- Cạnh nối tới node bị loại bị bỏ theo; số cạnh bỏ được ghi trong `meta.json`.
- Node được đánh số theo `uniprot_id` đã sắp xếp, nên cùng input cho cùng `node_index`.
- Đồ thị vô hướng: thêm cả `(i, j)` và `(j, i)`, bỏ self-loop và cặp trùng.
- Protein không có trong `splits` nhận cả ba mask `False`; số lượng ghi trong `meta.json`.

## Giữ lịch sử export

Mỗi lần đổi dữ liệu, đặt `--version` mới (ví dụ `v1.0-demo100`, `v1.0-demo100-MF`). Các thư mục version cũ được giữ nguyên để so sánh. `meta.json` ghi `dataset_version` và `inference_version` của embedding.

## Đọc dữ liệu cho PPD-16 / PPD-17

```python
import pandas as pd
import torch

data = torch.load("graph/exports/v1.0-demo100/ppi_graph.pt", weights_only=False)
node_index = pd.read_parquet("graph/exports/v1.0-demo100/node_index.parquet")
# node_index: uniprot_id, node_idx, split, in_mvp
```

Dùng `weights_only=False` vì `torch_geometric.data.Data` không nằm trong danh sách mặc định của `torch.load`. Chỉ nạp file export do repo tạo.

## Kiểm thử

```bash
cd processing
../ingestion/.venv/Scripts/python.exe -m pytest tests/test_graph_export.py -q
```
