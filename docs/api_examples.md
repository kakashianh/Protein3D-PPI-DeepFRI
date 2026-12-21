# PPD-20 — API examples và mã lỗi

API chạy mặc định tại `http://127.0.0.1:8000`; OpenAPI ở `http://127.0.0.1:8000/docs`.

## 1. Health check

```bash
curl -s http://127.0.0.1:8000/health
```

Response 200 khi Milvus Lite và JanusGraph đều sẵn sàng:

```json
{
  "status": "ok",
  "services": {
    "milvus": {"status": "ok", "collection": "protein_embeddings", "records": 300},
    "janusgraph": {"status": "ok", "proteins": 15987}
  },
  "error": null
}
```

Khi một dịch vụ không sẵn sàng (ví dụ thiếu file Milvus):

```json
{
  "status": "unavailable",
  "services": {
    "milvus": {"status": "unavailable", "message": "Milvus database not found at ..."},
    "janusgraph": {"status": "ok", "proteins": 15987}
  },
  "error": {"code": "DEPENDENCY_UNAVAILABLE", "message": "One or more dependencies are unavailable"}
}
```

HTTP status là `503`.

## 2. Dự đoán theo UniProt ID

```bash
curl -s -X POST http://127.0.0.1:8000/predict \
  -H "Content-Type: application/json" \
  -d '{"uniprot_id": "P04637", "top_k": 3}'
```

- `go_predictions`: tối đa `top_k` GO term mỗi namespace (MF, BP, CC), lấy từ PPD-19 cấu hình **D** (fusion); protein ngoài đồ thị PPI (12/100 protein demo) dùng cấu hình **B** (structure-only).
- `similar_proteins`: tối đa `top_k` protein tương tự theo embedding MF trong Milvus (PPD-12), không gồm chính protein truy vấn.
- `cluster`: cụm Leiden + thống kê PPD-17; `null` nếu protein không có trong đồ thị.
- `model_version`: `ablation-D-graphsage-0.1` hoặc `ablation-B-go-head-mlp-0.1`.

Response mẫu (đã rút gọn):

```json
{
  "uniprot_id": "P04637",
  "gene_name": "TP53",
  "go_predictions": [
    {"go_id": "GO:0031625", "name": "ubiquitin protein ligase binding", "namespace": "MF", "score": 0.732129},
    {"go_id": "GO:0000122", "name": "negative regulation of transcription by RNA polymerase II", "namespace": "BP", "score": 0.722526},
    {"go_id": "GO:0005739", "name": "mitochondrion", "namespace": "CC", "score": 0.875767}
  ],
  "similar_proteins": [
    {"uniprot_id": "Q8N8N0", "gene_name": "RNF152", "score": 0.740438}
  ],
  "cluster": {
    "cluster_id": 0,
    "size": 6,
    "density": 0.3333333333333333,
    "n_disease_genes": 3,
    "disease_ratio": 0.5,
    "top_go_terms": "GO:0005515 (6); GO:0003682 (3); GO:0031625 (3)",
    "is_abnormal": true,
    "reason": "density=0.3333<p10=0.5000 và n_disease_genes=3>=3",
    "has_disease_gene": true,
    "degree": 5
  },
  "model_version": "ablation-D-graphsage-0.1"
}
```

Ví dụ protein ngoài đồ thị (dùng B, `cluster` = null):

```bash
curl -s -X POST http://127.0.0.1:8000/predict \
  -H "Content-Type: application/json" \
  -d '{"uniprot_id": "A0A024RBG1", "top_k": 2}'
```

## 3. Dự đoán từ file cấu trúc

```bash
curl -s -X POST http://127.0.0.1:8000/predict/structure \
  -F "file=@protein.pdb" \
  -F "top_k=5"
```

- Nhận `.pdb`, `.cif`, `.mmcif`; chuỗi dài nhất có Cα được chọn (như PPD-7).
- Contact map Cα 10 Å (PPD-8), cắt ở 1500 residue (PPD-10), chạy DeepFRI MF/BP/CC (PPD-10/PPD-11).
- Không ghi kết quả vào Milvus. Thêm `-F "store=true" -F "uniprot_id=P12345"` để upsert embedding (cần `uniprot_id`).
- Response có `filename`, `length`, `truncated`, `go_predictions`, `similar_proteins` (tìm bằng embedding MF vừa tính), `model_version`, `stored`.

```bash
curl -s -X POST http://127.0.0.1:8000/predict/structure \
  -F "file=@protein.cif" -F "top_k=5" -F "store=true" -F "uniprot_id=P12345"
```

## 4. Protein lân cận

```bash
curl -s "http://127.0.0.1:8000/protein/P04637/neighbors?hops=1&limit=5"
```

```json
{
  "uniprot_id": "P04637",
  "hops": 1,
  "neighbors": [
    {"uniprot_id": "O15151", "gene_name": "MDM4", "score": 999},
    {"uniprot_id": "O96017", "gene_name": "CHEK2", "score": 999}
  ]
}
```

- `hops=1` gọi `neighbors_1`, `hops=2` gọi `neighbors_2` (PPD-14). Protein có trong Milvus nhưng không có cạnh PPI trả danh sách rỗng.

## 5. Cụm Leiden

```bash
curl -s http://127.0.0.1:8000/protein/P04637/cluster
```

```json
{
  "uniprot_id": "P04637",
  "gene_name": "TP53",
  "cluster": {
    "cluster_id": 0,
    "size": 6,
    "density": 0.3333333333333333,
    "n_disease_genes": 3,
    "disease_ratio": 0.5,
    "top_go_terms": "GO:0005515 (6); GO:0003682 (3); GO:0031625 (3)",
    "is_abnormal": true,
    "reason": "density=0.3333<p10=0.5000 và n_disease_genes=3>=3",
    "has_disease_gene": true,
    "degree": 5
  }
}
```

## 6. Mã lỗi

Mọi lỗi có dạng `{"error": {"code": "...", "message": "..."}}`.

| Trường hợp | HTTP | Mã lỗi |
| --- | --- | --- |
| UniProt ID sai định dạng | 422 | `INVALID_UNIPROT_ID` |
| Thiếu/sai tham số (`top_k`, `hops`, `limit`, ...) | 422 | `INVALID_REQUEST` |
| UniProt ID không có trong dữ liệu | 404 | `PROTEIN_NOT_FOUND` |
| Protein không có trong bảng cụm PPD-17 | 404 | `CLUSTER_NOT_FOUND` |
| File sai đuôi, rỗng hoặc không parse được | 422 | `INVALID_STRUCTURE_FILE` |
| File lớn hơn 5 MB | 413 | `FILE_TOO_LARGE` |
| Milvus Lite/JanusGraph/DeepFRI hoặc file predictions thiếu | 503 | `DEPENDENCY_UNAVAILABLE` |
| Chuỗi protein rỗng, ký tự lạ hoặc quá 2000 aa | 422 | `INVALID_SEQUENCE` |
| SMILES rỗng, quá 1000 ký tự hoặc RDKit không parse được | 422 | `INVALID_SMILES` |
| Thuốc ngoài thư viện demo / tham số sàng lọc sai | 422 | `INVALID_REQUEST` |
| Thiếu checkpoint PPD-22, Vina/Open Babel hoặc docking lỗi toàn bộ | 503 | `DEPENDENCY_UNAVAILABLE` |
| Lỗi suy luận model PPD-22 | 500 | `INFERENCE_FAILED` |
| Lỗi nội bộ khác | 500 | `INTERNAL_ERROR` |

Ví dụ:

```bash
curl -s -X POST http://127.0.0.1:8000/predict \
  -H "Content-Type: application/json" -d '{"uniprot_id": "P09999"}'
# HTTP 404 {"error": {"code": "PROTEIN_NOT_FOUND", "message": "Protein P09999 was not found"}}
```

## 7. Giới hạn và thời gian

| Mục | Giới hạn |
| --- | --- |
| `top_k` | 1–100 (mặc định 10) |
| `limit` lân cận | 1–100 (mặc định 20) |
| `hops` | 1 hoặc 2 (mặc định 1) |
| Kích thước file upload | 5 MB (`API_MAX_UPLOAD_BYTES`) |
| Độ dài protein upload | 1500 residue (`DEEPFRI_MAX_LENGTH`) |
| Số protein trong Milvus demo | 100 protein (300 bản ghi) |
| `sequence` (PPD-22) | 1–2000 aa, 20 amino acid chuẩn |
| `smiles` (PPD-22) | 1–1000 ký tự, RDKit hợp lệ |
| `limit` sàng lọc thuốc | 1–20 (mặc định 3); ~55 giây/thuốc |

Thời gian đo trên Docker Desktop (CPU, image `protein3d-deepfri-api`, JanusGraph healthy):

- Khởi động container đến `/health` trả 200: khoảng 5–8 giây sau restart (khoảng 22–27 giây ở lần khởi động đầu tiên, tùy cache ổ đĩa; API nạp trước cache predictions/GO/clusters trong lúc khởi động); RAM sau khi sẵn sàng khoảng 330 MiB.
- `GET /health`: khoảng 0,7 giây sau khi đã khởi động (kiểm tra Milvus Lite + đếm node JanusGraph).
- `POST /predict` với `P04637`, `top_k=2`: khoảng 0,15–0,34 giây ở lần gọi đầu sau khi khởi động (cache đã nạp sẵn), các lần sau khoảng 0,03 giây. Protein ngoài đồ thị `A0A024RBG1` khoảng 0,03–0,15 giây.
- `GET /protein/P04637/neighbors?hops=1&limit=3`: khoảng 0,34 giây; `GET /protein/P04637/cluster`: khoảng 0,02 giây.
- `POST /predict/structure` (`.cif` thật): lần gọi đầu khoảng 21,5 giây (nạp 3 model DeepFRI + dự đoán chuỗi 14 aa); lần sau chuỗi 269 aa khoảng 9,7 giây; file `.pdb` 20 aa khoảng 0,8 giây khi model đã nạp. RAM sau khi nạp model khoảng 700 MiB.

Header `X-Request-ID` (lấy từ request hoặc sinh mới) và `X-Process-Time-Ms` có trong mọi response.

## 8. PPD-22 therapeutics endpoints

Thư viện thuốc demo và target lấy từ `therapeutics/config.yaml` (12 thuốc, EGFR P00533).

### Dự đoán độc tính

```bash
curl -s -X POST http://127.0.0.1:8000/predict/toxicity \
  -H "Content-Type: application/json" -d '{"sequence": "MKVLAAGIVGLNLGGK"}'
```

```json
{
  "sequence_length": 16,
  "probability": 0.933227,
  "threshold": 0.5,
  "is_toxic": true,
  "label": "toxic",
  "model_version": "toxicity-mlp-0.1"
}
```

(Giá trị trên là kết quả chạy thật với chuỗi ví dụ; kết quả thay đổi theo chuỗi đầu vào.)

### Dự đoán tương tác thuốc – protein

```bash
curl -s -X POST http://127.0.0.1:8000/predict/dti \
  -H "Content-Type: application/json" \
  -d '{"smiles": "CC(=O)Oc1ccccc1C(=O)O", "sequence": "MKVLAAGIVGLNLGGK"}'
```

```json
{
  "smiles": "CC(=O)Oc1ccccc1C(=O)O",
  "sequence_length": 16,
  "pkd": 3.2763,
  "active": false,
  "threshold": 7.0,
  "model_version": "dti-mlp-0.1"
}
```

- `pkd = 9 - log10(Kd nM)`; `active = pkd >= threshold` (mặc định 7.0, tức Kd ≤ 100 nM).
- `smiles` sai định dạng trả `422 INVALID_SMILES`; chuỗi sai trả `422 INVALID_SEQUENCE`.

### Sàng lọc thuốc (docking)

```bash
curl -s -X POST http://127.0.0.1:8000/drugs/screen \
  -H "Content-Type: application/json" -d '{"drugs": ["gefitinib", "amoxicillin"], "limit": 2}'
```

- Body: `drugs` (tùy chọn, tên thuốc trong `therapeutics/config.yaml`), `limit` (1–20, mặc định 3), `refresh` (mặc định false).
- Response: `target_uniprot`, `target_name`, `box_center`, `box_size`, `n_drugs_requested`, `n_drugs_docked`, `failed` (danh sách `{drug, error}`), `duration_seconds`, `results` (danh sách `{rank, drug_name, affinity_kcal_mol, pose_file}` đã xếp hạng, ái lực âm hơn tốt hơn).
- Endpoint ghi đè `results/therapeutics/screening_<UniProt>.csv` và `_meta.json` bằng lần chạy gần nhất; chạy chậm (~55 giây/thuốc) nên UI đặt timeout 900 giây.
