# PPD-20 — FastAPI endpoint dự đoán chức năng và truy vấn protein lân cận

**Epic:** PPD-4 (Evaluation & Serving) · **Nhãn:** `api`, `demo` · **Trạng thái:** Done (nhánh `feat/PPD-20-api`)
**Phụ thuộc:** [PPD-11](../PPD-11/plan.md), [PPD-12](../PPD-12/plan.md), [PPD-14](../PPD-14/plan.md), [PPD-17](../PPD-17/plan.md), [PPD-19](../PPD-19/plan.md)
**Bàn giao:** demo cuối của epic PPD-4

## 1. Mục tiêu

Cung cấp endpoint `POST` nhận UniProt ID hoặc file PDB/mmCIF. Trả về:
- Nhãn GO dự đoán kèm điểm.
- Top-k protein tương tự từ Milvus.
- Cụm Leiden của protein đó.

API chạy trong Docker Compose cùng Milvus và JanusGraph, có tài liệu OpenAPI và ví dụ `curl`.

## 2. Phạm vi

### Trong phạm vi
- Endpoint dự đoán theo UniProt ID và theo file upload.
- Endpoint truy vấn lân cận PPI (bậc 1).
- Endpoint health check.
- Xử lý lỗi đầu vào rõ ràng.
- Docker Compose, tài liệu, ví dụ `curl`.

### Ngoài phạm vi
- Huấn luyện model → [PPD-13](../PPD-13/plan.md), [PPD-16](../PPD-16/plan.md), [PPD-19](../PPD-19/plan.md).
- Nạp dữ liệu vào Milvus/JanusGraph → [PPD-12](../PPD-12/plan.md), [PPD-14](../PPD-14/plan.md).
- Phân quyền, xác thực người dùng, tính phí → không làm trong MVP.

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-11](../PPD-11/plan.md) | Đi trước | Hàm `predict()` và embedding mới nhất |
| [PPD-12](../PPD-12/plan.md) | Đi trước | `search_by_vector`, `search_by_uniprot`, `get_by_id` |
| [PPD-14](../PPD-14/plan.md) | Đi trước | `neighbors_1(uid, limit)` |
| [PPD-17](../PPD-17/plan.md) | Đi trước | Mapping protein → `cluster_id`, `cluster_stats` |
| [PPD-19](../PPD-19/plan.md) | Đi trước | Chọn cấu hình/model tốt nhất để phục vụ |
| [PPD-10](../PPD-10/plan.md) | Đi trước | Image DeepFRI để chạy inference khi nhận file mới |
| [PPD-18](../PPD-18/plan.md) | Tham chiếu | Thang điểm GO phải khớp module đánh giá |

## 4. Thiết kế

### 4.1 Endpoint
| Method | Path | Mô tả |
| --- | --- | --- |
| `GET` | `/health` | Trạng thái API và kết nối Milvus/JanusGraph |
| `POST` | `/predict` | Body JSON `{"uniprot_id": "P04637", "top_k": 10}` |
| `POST` | `/predict/structure` | Upload file `.pdb` / `.cif`, form-data |
| `GET` | `/protein/{uniprot_id}/neighbors?hops=1&limit=20` | Lân cận PPI |
| `GET` | `/protein/{uniprot_id}/cluster` | Cụm Leiden và thống kê cụm |

### 4.2 Response `/predict`
```json
{
  "uniprot_id": "P04637",
  "gene_name": "TP53",
  "go_predictions": [{"go_id": "GO:0006281", "name": "DNA repair", "namespace": "BP", "score": 0.87}],
  "similar_proteins": [{"uniprot_id": "...", "gene_name": "...", "score": 0.95}],
  "cluster": {"cluster_id": 12, "size": 34, "disease_ratio": 0.41},
  "model_version": "deepfri_gcn_v1"
}
```

### 4.3 Xử lý lỗi
| Trường hợp | HTTP | Mã lỗi |
| --- | --- | --- |
| UniProt ID không có | 404 | `PROTEIN_NOT_FOUND` |
| File sai định dạng | 422 | `INVALID_STRUCTURE_FILE` |
| File quá lớn | 413 | `FILE_TOO_LARGE` |
| Milvus/JanusGraph không kết nối được | 503 | `DEPENDENCY_UNAVAILABLE` |
| Lỗi nội bộ | 500 | `INTERNAL_ERROR` |

### 4.4 Cấu trúc project
```
api/main.py          # FastAPI app
api/routers/         # predict, protein, health
api/services/        # milvus, graph, cluster, inference
api/models/          # pydantic schema
api/Dockerfile
docker-compose.yml
```

## 5. Các bước triển khai

### Step 1 — Khung API
- [x] Tạo `api/` với FastAPI, pydantic schema cho request/response.
- [x] Cấu hình bằng biến môi trường (host Milvus, host Gremlin, đường dẫn model).
- [x] Thêm middleware log request ID và thời gian xử lý.
- [x] Viết `GET /health` kiểm tra kết nối các dịch vụ.

### Step 2 — Endpoint theo UniProt ID
- [x] Lấy embedding và điểm GO từ Milvus theo `uniprot_id`.
- [x] Lấy top-k protein tương tự bằng `search_by_vector`.
- [x] Lấy cụm Leiden từ Parquet hoặc PostgreSQL của [PPD-17](../PPD-17/plan.md).
- [x] Trả lỗi `404` với mã rõ ràng khi ID không tồn tại.

### Step 3 — Endpoint nhận file cấu trúc
- [x] Nhận file upload, kiểm tra đuôi và kích thước.
- [x] Chạy parse mmCIF và tính contact map theo đúng logic của [PPD-7](../PPD-7/plan.md) / [PPD-8](../PPD-8/plan.md).
- [x] Gọi `predict()` của [PPD-11](../PPD-11/plan.md) trong image DeepFRI.
- [x] Trả kết quả mà không ghi vào Milvus (không làm bẩn dữ liệu), trừ khi có cờ `store=true`.

### Step 4 — Endpoint lân cận
- [x] Gọi `neighbors_1` của [PPD-14](../PPD-14/plan.md), giới hạn `limit`.
- [x] Hỗ trợ `hops=1` hoặc `2`, mặc định 1.
- [x] Trả danh sách có `gene_name` và `score`.

### Step 5 — Docker Compose
- [x] Thêm service `api` vào compose, phụ thuộc `milvus`, `janusgraph`.
- [x] Thêm `healthcheck` và `depends_on: condition: service_healthy`.
- [x] Chạy `docker compose up` và kiểm tra toàn hệ thống khởi động được.
- [x] Ghi lại thời gian khởi động và dung lượng RAM cần thiết.

### Step 6 — Tài liệu và ví dụ
- [x] Kiểm tra `/docs` hiển thị đủ schema OpenAPI, có mô tả từng endpoint.
- [x] Viết `docs/api_examples.md` với ví dụ `curl` cho từng endpoint.
- [x] Thêm ví dụ response mẫu và mã lỗi.
- [x] Ghi rõ giới hạn: kích thước file, số `top_k`, thời gian xử lý.

### Step 7 — Kiểm thử
- [x] Test `/health` khi tắt Milvus: trả `503`.
- [x] Test `/predict` với ID hợp lệ, ID không tồn tại, ID sai định dạng.
- [x] Test upload file hợp lệ và file rỗng.
- [x] Test `top_k` vượt giới hạn: trả `422`.

## 6. Kiểm thử và kiểm chứng

- `docker compose up` khởi động cả API, Milvus, JanusGraph.
- Ví dụ `curl` trong tài liệu chạy được và trả kết quả đúng.
- Mã lỗi khớp bảng ở 4.3.
- Thời gian phản hồi `/predict` với ID có sẵn dưới 1 giây.

## 7. Định nghĩa hoàn thành (DoD)

- [x] API chạy trong Docker, có ví dụ request.
- [x] Có tài liệu OpenAPI và `curl` cho từng endpoint.
- [x] Xử lý lỗi đầu vào rõ ràng (ID không tồn tại, file không hợp lệ).
- [x] Trả nhãn GO, top-k protein tương tự, cụm Leiden.
- [x] Demo chạy được từ đầu đến cuối trên máy sạch.

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| API phụ thuộc 3 dịch vụ | Khó khởi động | Healthcheck, thông báo lỗi rõ, tài liệu thứ tự khởi động |
| Inference file mới chậm | Timeout | Giới hạn kích thước, timeout rõ, trả 202 nếu cần |
| Milvus/JanusGraph hết RAM | API lỗi | Giới hạn dung lượng, hướng dẫn cấu hình tối thiểu |
| Điểm GO khác thang đo với báo cáo | Số liệu không khớp | Dùng cùng model và ngưỡng với [PPD-18](../PPD-18/plan.md) |

## 9. Câu hỏi mở

- Có cần lưu kết quả dự đoán từ file upload không?
- Có giới hạn số request mỗi phút cho demo công khai không?

## 10. Ghi chú nhận bàn giao từ PPD-14

- Dùng `from graph.queries import neighbors_1`; `neighbors_1(uid, limit=20)` trả `[{"uniprot_id", "gene_name", "score"}]`, protein lạ trả `[]`. Có `neighbors_2(uid, limit)` cho `hops=2`. Xem `docs/graph_schema.md`; kết nối qua `JANUSGRAPH_URL`.

## 12. Ghi chú nhận bàn giao từ PPD-16

- Predictions GNN (GraphSAGE, GAT) cho 3 namespace: `ingestion/data/processed/gnn_predictions/{model}/{namespace}/predictions.parquet` (format `uniprot_id, go_id, score, namespace, split, model_version`).
- Checkpoint + metadata: `models/gnn/{model}/{namespace}/checkpoint.pt`, `metrics.json`, `label_encoder.json`.
- Bảng so sánh baseline PPD-13 và GNN (module PPD-18, 8 test / 10 val protein có trong đồ thị): `results/gnn_comparison.csv`, `results/gnn_comparison.md`. Chạy lại toàn bộ: `cd processing && python -m gnn all`.
- Kết quả demo: MF GraphSAGE test Fmax 0,5217 vs baseline 0,4871; BP 0,1794 vs 0,1763; CC thấp hơn baseline (0,3011–0,3197 vs 0,3724). Không đủ kết luận do đồ thị chỉ có 17 cạnh / 69 node bậc 0.
- So sánh phải cùng tập protein và cùng tập GO term của split (xem `results/gnn_comparison.md`); code nằm ở `processing/gnn/`, chi tiết ở `processing/gnn/README.md`.


## 13. Ghi chú nhận bàn giao từ PPD-17

- Mapping protein → cụm: `ingestion/data/processed/clusters/clusters.parquet` (`cluster_id, uniprot_id, gene_name, size_cluster, degree, has_disease_gene`).
- Thống kê cụm: `ingestion/data/processed/clusters/cluster_stats.parquet` (`cluster_id, size, density, n_disease_genes, disease_ratio, top_go_terms, is_abnormal, reason`); cụm bất thường: `ingestion/data/processed/clusters/abnormal_clusters.csv`.
- Metadata (alpha, resolution, seed, modularity, tiêu chí): `ingestion/data/processed/clusters/metadata.json`.
- Chạy lại: `ingestion/.venv/Scripts/python.exe -m analysis`; chi tiết và giới hạn: `docs/clusters.md`, `analysis/README.md`. Dữ liệu demo: 88 protein, 75 cụm (69 cụm đơn lẻ do đồ thị thưa), 1 cụm bất thường (cụm 0).

## 14. Ghi chú nhận bàn giao từ PPD-19

- Cấu hình chọn cho API: **D (fusion, GraphSAGE, DeepFRI embedding + PPI)** theo mean val Fmax trên 3 namespace (0,2823; AUPR val 0,1517). Khoảng cách với A/B/C rất nhỏ (0,273–0,278) vì đây là demo 100 protein; nếu truy vấn protein không có trong đồ thị export (chỉ 88/100 protein demo) thì cấu hình B (structure-only) phủ đủ 100 protein.
- Điểm và checkpoint: `ingestion/data/processed/ablation_predictions/D/{namespace}/predictions_seed{seed}.parquet` (format PPD-18), checkpoint `models/ablation/D/{namespace}/checkpoint.pt` + `metrics.json` (dùng cùng trọng số với `models/gnn/graphsage/{namespace}/checkpoint.pt`, đã kiểm tra chéo lệch 0.0). Predictions của B ở `ablation_predictions/B/{namespace}/`.
- Bảng so sánh và giới hạn: `experiments/ablation/results/metrics.csv`, `ablation_table.md`, `contribution.md`; chạy lại bằng `ingestion/.venv/Scripts/python.exe -m experiments.ablation report`.
- Thang điểm GO khi API trả về phải khớp model đã chọn (B: `models/go_head`; D: `models/gnn/graphsage`/`models/ablation/D`) và ngưỡng của PPD-18. Ghi chú: metric PPD-19 tính trên tập GO term cố định của 88 protein (MF 231, BP 476, CC 141 term) nên AUPR khác bảng PPD-16 (tính theo term từng split); Fmax của checkpoint tốt khớp PPD-16/PPD-13 (MF test B 0,4871; D 0,5217).
- Không dùng cột cụm Leiden (PPD-17) trong ablation; đã có `clusters.parquet` nếu cần hiển thị kèm.

## 15. Kết quả triển khai PPD-20

- Mã nguồn API: `api/` (`main.py`, `config.py`, `errors.py`, `validation.py`, `deps.py`, `models/schemas.py`, `routers/{health,predict,protein}.py`, `services/{vector_store,predictions,clusters,graph,inference,go_names}.py`), `api/Dockerfile`, `api/requirements.txt`, `api/README.md`.
- Tài liệu: OpenAPI tự động ở `/docs`, ví dụ `curl`/response/mã lỗi ở `docs/api_examples.md`.
- Thêm `parse_pdb` vào `processing/parse_cif/parser.py` (Biopython, dùng lại `_residue_frame`); parser có bảng 20 amino acid chuẩn nội bộ để chạy được khi image API chỉ có Biopython (không cần Biotite).
- `docker-compose.yml`: thêm service `api` (profile `api`, port 8000, healthcheck `/health`, `depends_on` JanusGraph healthy, mount repo + `models` read-only); `janusgraph` thuộc profile `graph` và `api`. Không thêm container Milvus vì PPD-12 dùng Milvus Lite chạy trong tiến trình API (tiết kiệm RAM); `/health` kiểm tra file DB Milvus Lite. Thêm `.dockerignore` để không gửi `ingestion/data`, `models`, `.venv` vào build context.
- Image API: Python 3.11 + FastAPI 0.115.6 + `tensorflow-cpu==2.15.1` (Keras 2, tương thích model DeepFRI; TF 2.13.1 xung đột `typing-extensions` với FastAPI) + `pymilvus==2.5.10` (protobuf 4.x cho TF) + `milvus-lite==3.2.2` + `pyarrow==16.1.0`.
- Kiểm thử tự động: `cd processing && ../ingestion/.venv/Scripts/python.exe -m pytest tests/test_api.py tests/test_parse_cif_parser.py -q -W ignore` → 37 passed (sau review bổ sung test không trộn cấu hình D/B, cắt chuỗi upload, lỗi 500, PDB nhiều model/HETATM).
- Chạy Docker thật (`docker compose --profile api up -d` với JanusGraph healthy, 15.987 protein, Milvus Lite 300 bản ghi):
  - Khởi động đến `/health` 200: ~22–24 giây; RAM ~330 MiB khi rảnh, ~700 MiB sau khi nạp model DeepFRI.
  - `GET /health` 200 (~0,7 giây): Milvus ok 300 bản ghi, JanusGraph ok 15.987 protein.
  - `POST /predict` P04637: 200 (~0,03 giây, cấu hình D, `ablation-D-graphsage-0.1`, có cụm Leiden); `A0A024RBG1`: 200 (~0,08 giây, cấu hình B, `cluster=null`).
  - `GET /protein/P04637/neighbors?hops=1&limit=3`: 200 (~0,34 giây); `GET /protein/P04637/cluster`: 200 (~0,02 giây).
  - `POST /predict/structure`: upload `ingestion/data/raw/P04637/pdb_9C5S.cif` (14 aa) 200 ~21,5 giây lần đầu (nạp 3 model); `P00533/pdb_8A27.cif` (269 aa) 200 ~9,7 giây; file `.pdb` 20 aa 200 ~0,8 giây khi model đã nạp; `store=false` nên không ghi vào Milvus demo.
  - Kiểm tra lỗi thật: ID không tồn tại 404 `PROTEIN_NOT_FOUND`, ID sai 422 `INVALID_UNIPROT_ID`, file sai đuôi/rỗng 422 `INVALID_STRUCTURE_FILE`, thiếu TensorFlow (local venv) 503 `DEPENDENCY_UNAVAILABLE`, `top_k` vượt 100 422 `INVALID_REQUEST`.
- Lưu ý vận hành: lần upload đầu tiên nạp 3 model DeepFRI (~20 giây); dữ liệu upload chỉ ghi Milvus khi `store=true` kèm `uniprot_id`.
- Review PR #25: sửa `.gitignore` (`models/` → `/models/`) để `api/models/schemas.py` và `api/models/__init__.py` được commit (trước bị bỏ sót khỏi PR); chọn cấu hình D/B theo từng protein trong `PredictionService`; bỏ phần không dùng; thêm test (37 passed); kiểm tra lại Docker image có `api/models` và endpoint thật sau restart.
- Tối ưu `/predict` lần đầu: thêm warm-up trong lifespan (`api/main.py`, `api/deps.py`) nạp trước Milvus Lite, predictions D/B, bảng cụm, tên GO và inference service; lỗi warm-up chỉ ghi log, không làm hỏng `/health` (test 503 khi thiếu Milvus vẫn đạt). `GoNameLookup` đọc OBO bỏ qua `[Typedef]`, cache OBO dùng chung, chỉ đọc tên DeepFRI dự phòng khi OBO thiếu term. Đo lại Docker: `/health` 200 sau ~5–8 giây restart (cache ổ đĩa), `/predict` P04637 lần đầu **0,15–0,34 giây**, B lần đầu 0,03–0,15 giây, các lần sau ~0,03 giây; test 38 passed.
