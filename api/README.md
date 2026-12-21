# PPD-20 — FastAPI serving API

Dịch vụ HTTP dự đoán chức năng (GO) và truy vấn protein lân cận/cụm cho Protein3D-PPI-DeepFRI.

## Thành phần

- `api/main.py`: tạo FastAPI app, middleware log `X-Request-ID` / `X-Process-Time-Ms`, xử lý lỗi theo mã thống nhất.
- `api/models/schemas.py`: Pydantic request/response (OpenAPI ở `/docs`).
- `api/routers/`:
  - `health.py`: `GET /health` kiểm tra Milvus Lite và JanusGraph; trả `503 DEPENDENCY_UNAVAILABLE` nếu một dịch vụ không sẵn sàng.
  - `predict.py`: `POST /predict` (theo UniProt ID) và `POST /predict/structure` (upload `.pdb` / `.cif`).
  - `protein.py`: `GET /protein/{uniprot_id}/neighbors?hops=1|2&limit=20` và `GET /protein/{uniprot_id}/cluster`.
  - `therapeutics.py` (PPD-22): `POST /predict/toxicity`, `POST /predict/dti` và `POST /drugs/screen`.
- `api/services/`:
  - `vector_store.py`: mở Milvus Lite (PPD-12), lấy metadata, tìm top-k tương tự (embedding MF), tìm theo vector, upsert khi `store=true`.
  - `predictions.py`: đọc predictions PPD-19 (`D` fusion trước, fallback `B` structure-only cho 12 protein ngoài đồ thị), top-k GO mỗi namespace.
  - `clusters.py`: đọc `clusters.parquet` + `cluster_stats.parquet` của PPD-17.
  - `graph.py`: gọi `neighbors_1` / `neighbors_2` của PPD-14 trên JanusGraph.
  - `inference.py`: parse mmCIF (PPD-7 `parse_cif`) hoặc PDB (`parse_pdb` mới, cùng logic residue), contact map Cα 10 Å (PPD-8), gọi `DeepFRIPredictor` (PPD-10/PPD-11) cho MF/BP/CC.
  - `go_names.py`: tên GO từ `go-basic.obo`, fallback `deepfri_batch/go_predictions`.
  - `therapeutics.py` (PPD-22): nạp checkpoint `models/therapeutics/{toxicity,dti}`, ESM-2 8M lazy, RDKit Morgan fingerprint và gọi `therapeutics.screening.run_screening` cho `/drugs/screen`.
- `api/config.py`: cấu hình bằng biến môi trường.

## Cấu hình (biến môi trường)

| Biến | Mặc định | Ghi chú |
| --- | --- | --- |
| `API_DATA_ROOT` | `ingestion/data` | gốc dữ liệu |
| `MILVUS_DB_PATH` | `<data>/processed/vector_db/milvus_lite.db` | Milvus Lite |
| `JANUSGRAPH_URL` | `ws://127.0.0.1:8182/gremlin` | Gremlin Server |
| `PREDICTIONS_DIR` | `<data>/processed/ablation_predictions` | predictions PPD-19 |
| `PRIMARY_CONFIG` / `FALLBACK_CONFIG` | `D` / `B` | cấu hình ưu tiên / dự phòng |
| `CLUSTERS_DIR` | `<data>/processed/clusters` | bảng PPD-17 |
| `GO_OBO_PATH` | `<data>/raw/sources/go-basic.obo` | tên GO |
| `DEEPFRI_GO_PREDICTIONS` | `<data>/processed/deepfri_batch/go_predictions` | fallback tên GO |
| `DEEPFRI_MODELS_DIR` | `models/deepfri/trained_models` | weight DeepFRI |
| `API_MAX_UPLOAD_BYTES` | `5242880` (5 MB) | giới hạn file upload |
| `API_MAX_TOP_K` / `API_MAX_NEIGHBORS` | `100` | giới hạn `top_k` / `limit` |
| `DEEPFRI_MAX_LENGTH` | `1500` | cắt chuỗi/contact map khi upload (như PPD-10) |
| `CONTACT_MAP_THRESHOLD` | `10.0` | ngưỡng Cα (Å) |
| `THERAPEUTICS_MODELS_DIR` | `models/therapeutics` | checkpoint PPD-22 |
| `THERAPEUTICS_CONFIG` | `therapeutics/config.yaml` | cấu hình thuốc/pocket PPD-22 |
| `API_MAX_SEQUENCE_LENGTH` | `2000` | độ dài chuỗi tối đa cho `/predict/toxicity`, `/predict/dti` |

## Chạy local

Cần dữ liệu PPD-7..PPD-19 (import trong `ingestion/data`, model trong `models`), JanusGraph cho endpoint lân cận/health, và TensorFlow cho upload cấu trúc.

```bash
docker compose --profile graph up -d janusgraph
ingestion/.venv/Scripts/python.exe -m uvicorn api.main:app --host 127.0.0.1 --port 8000
```

- `GET http://127.0.0.1:8000/docs`: OpenAPI.
- Test không cần mạng/TensorFlow: `cd processing && ../ingestion/.venv/Scripts/python.exe -m pytest tests/test_api.py -q -W ignore`.

Ghi chú: `ingestion/.venv` không cài TensorFlow, nên `POST /predict/structure` với file hợp lệ trả `503 DEPENDENCY_UNAVAILABLE` khi chạy local bằng venv này; các kiểm tra parse/contact map/GO được test bằng predictor giả. Image Docker (bên dưới) có TensorFlow + DeepFRI nên endpoint upload chạy thật.

## Chạy bằng Docker Compose

Image API dựa trên Python 3.11 (cần `milvus-lite`, `pymilvus`, `gremlinpython`) và cài thêm TensorFlow CPU + DeepFRI như image PPD-10. `api/requirements.txt` dùng `tensorflow-cpu==2.15.1` (vẫn Keras 2 cho model DeepFRI) và `pymilvus==2.5.10` để tránh xung đột `typing-extensions` / `protobuf` với FastAPI và `milvus-lite` 3.2.2.

```bash
docker compose --profile api build api
docker compose --profile api up -d
docker compose --profile api ps
curl http://127.0.0.1:8000/health
```

- `janusgraph` thuộc profile `graph` và `api`; `api` chờ `janusgraph` healthy rồi mới chạy.
- Profile `api` giờ gồm cả service `ui` của PPD-21 (cổng 8501); nếu chỉ muốn API, chạy `docker compose --profile api up -d api`.
- Milvus Lite chạy trong tiến trình API (PPD-12 chọn Milvus Lite thay cho Milvus server để tiết kiệm RAM), nên không có container Milvus riêng; `/health` kiểm tra file DB và số bản ghi.
- Volume: repo mount vào `/workspace`, `models` mount vào `/models` (read-only).
- Dừng: `docker compose --profile api down` (không xóa volume JanusGraph).

## Ví dụ request

Xem `docs/api_examples.md` cho `curl`, response mẫu và bảng mã lỗi.

## Giới hạn

- Upload chỉ xử lý một chuỗi protein (chuỗi dài nhất có Cα, giống PPD-7); không ghép nhiều chuỗi, không xử lý ligand/water.
- `POST /predict` dùng predictions PPD-19 seed 0 (cấu hình D, fallback B) cho 100 protein demo; protein thêm qua `store=true` chưa có GO predictions của D/B nên trả `go_predictions` rỗng.
- `similar_proteins` dùng embedding MF (như PPD-12) và loại chính protein truy vấn.
- `top_k` / `limit` tối đa 100; file upload tối đa 5 MB; upload cắt ở 1500 residue.
- API nạp trước cache predictions, tên GO, cụm Leiden và mở Milvus Lite lúc khởi động (lỗi được ghi log và bỏ qua để `/health` vẫn trả 503 đúng nếu thiếu phụ thuộc); nhờ đó `/predict` lần đầu sau khởi động khoảng 0,15–0,34 giây, các lần sau khoảng 0,03 giây.
- Lần gọi upload đầu tiên nạp 3 model DeepFRI (MF/BP/CC), sau đó model được cache trong tiến trình.
- Chưa có xác thực/giới hạn tần suất (ngoài phạm vi MVP).

## PPD-22 — Therapeutics (Step 5)

Ba endpoint mới (chi tiết request/response và mã lỗi ở `docs/api_examples.md`):

- `POST /predict/toxicity`: độc tính protein từ chuỗi (ESM-2 8M + MLP).
- `POST /predict/dti`: ái lực thuốc–protein (pKd) từ SMILES + chuỗi (ESM-2 + Morgan fingerprint + MLP).
- `POST /drugs/screen`: docking AutoDock Vina và xếp hạng thuốc trong thư viện demo; chậm (~55 giây/thuốc), mặc định `limit=3`.

Chạy local bằng venv (không cần Docker; các endpoint này không cần JanusGraph/TensorFlow):

```bash
ingestion/.venv/Scripts/python.exe -m uvicorn api.main:app --host 127.0.0.1 --port 8000
```

Test: `cd processing && ../ingestion/.venv/Scripts/python.exe -m pytest tests/test_therapeutics_api.py tests/test_api.py tests/test_ui.py -q -W ignore`.
Khi thiếu checkpoint `models/therapeutics/<toxicity|dti>/checkpoint.pt` hoặc thiếu Vina/Open Babel, API trả `503 DEPENDENCY_UNAVAILABLE` (chạy `python -m therapeutics toxicity|dti|screening` để tạo trước).
