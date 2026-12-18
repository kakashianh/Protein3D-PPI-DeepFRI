# PPD-16 — GNN GraphSAGE/GAT trên đồ thị PPI

Huấn luyện GraphSAGE và GAT để dự đoán đa nhãn GO từ embedding DeepFRI và đồ thị PPI đã export ở PPD-15.

## Dữ liệu vào

- `graph/exports/v1.0-demo100-{MF,BP,CC}/` (PPD-15): `ppi_graph.pt`, `meta.json`, `node_index.parquet`. Tạo lại bằng:
  ```bash
  for ns in MF BP CC; do
    ingestion/.venv/Scripts/python.exe -m graph_build.export --version v1.0-demo100-$ns --namespace $ns
  done
  ```
- Dữ liệu demo: 88 node (protein có embedding trong JanusGraph), 17 cạnh vô hướng, 69 node bậc 0, mask 70/10/8.
- Term của model: GO term có ít nhất `min_positives` (mặc định 3) protein dương trong `train_mask`.

## Model

- `graphsage`: `SAGEConv(D, hidden) -> ReLU -> Dropout -> SAGEConv(hidden, hidden) -> ReLU -> LayerNorm -> Dropout -> Linear(hidden, C)`.
- `gat`: `GATConv(D, hidden/heads, heads) -> ELU -> Dropout -> GATConv(hidden, hidden/heads, heads) -> ELU -> LayerNorm -> Dropout -> Linear(hidden, C)`.
- Loss `BCEWithLogitsLoss` có `pos_weight = neg/pos` (chặn trên 20), Adam.
- Train chỉ dùng `train_mask` cho loss; chọn epoch và seed theo val Fmax tính bằng `evaluation.metrics.fmax` của PPD-18 (chỉ thấy term của model). Test không dùng để chọn epoch/seed; test chỉ tính để báo cáo.
- Đây là bài toán transductive: lượt forward dùng feature và cạnh của toàn bộ đồ thị (kể cả node test), nhưng không bao giờ dùng nhãn của val/test để tính loss hay chọn checkpoint.
- `edge_attr` chưa dùng trong message passing (đồ thị demo quá thưa); vẫn giữ trong file export.

## Chạy

```bash
cd processing
python -m gnn train       # 2 model x 3 namespace x 3 seed
python -m gnn predict     # ghi điểm theo format PPD-18
python -m gnn compare     # so sánh với baseline PPD-13 bằng module evaluation
python -m gnn all         # chạy cả ba bước
```

Tùy chọn: `--models graphsage,gat`, `--namespaces MF,BP,CC`, `--seeds 0,1,2`, `--min-positives`, `--hidden`, `--dropout`, `--lr`, `--epochs`, `--patience`, `--heads` (hoặc sửa `config.yaml`).

## Đầu ra

- `models/gnn/{model}/{namespace}/checkpoint.pt`, `metrics.json`, `label_encoder.json` (thư mục `models/` không commit).
- `ingestion/data/processed/gnn/{model}/{namespace}/train_seed{seed}.csv`, `metrics.json`.
- `ingestion/data/processed/gnn_predictions/{model}/{namespace}/predictions.parquet`: `uniprot_id, go_id, score, namespace, split, model_version`.
- `results/gnn_comparison.csv`, `results/gnn_comparison.md`: so sánh baseline PPD-13 và GNN trên cùng protein của đồ thị export (8 test, 10 val), cùng nhãn và module evaluation PPD-18.

## Giới hạn

Chỉ 88/100 protein demo có embedding và nằm trong mạng PPI, đồ thị còn 17 cạnh vô hướng và 69 node bậc 0. Kết quả chỉ là minh hoạ pipeline, chưa đủ để kết luận PPI giúp hay không.
