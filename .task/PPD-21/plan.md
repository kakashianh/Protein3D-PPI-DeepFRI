# PPD-21 — UI demo đơn giản cho API dự đoán chức năng

**Epic:** PPD-4 (Evaluation & Serving) · **Nhãn:** `api`, `ui`, `demo` · **Trạng thái:** Done (nhánh `feat/PPD-21-ui-demo`)
**Phụ thuộc:** [PPD-20](../PPD-20/plan.md)
**Bàn giao:** giao diện demo cuối của epic PPD-4

## 1. Mục tiêu

Làm một giao diện web đơn giản để demo các chức năng của API [PPD-20](../PPD-20/plan.md):
- Nhập UniProt ID, xem nhãn GO dự đoán, protein tương tự và cụm Leiden.
- Upload file cấu trúc `.pdb` / `.cif`, xem kết quả dự đoán từ DeepFRI.
- Xem protein lân cận (PPI) và thống kê cụm.
- Xem trạng thái `/health` của API.

UI chỉ gọi API qua HTTP, không đọc dữ liệu hay model trực tiếp. UI dùng Streamlit để làm nhanh, không cần frontend build.

## 2. Phạm vi

### Trong phạm vi
- Một ứng dụng Streamlit một trang, có các tab cho từng chức năng.
- Client gọi API (`ui/api_client.py`) có timeout, xử lý lỗi theo mã lỗi.
- Hiển thị bảng GO theo namespace (MF/BP/CC), bảng protein tương tự, bảng lân cận, thông tin cụm.
- Upload file cấu trúc với `top_k`, tùy chọn `store=true`.
- Banner trạng thái API, thông báo lỗi rõ ràng, không crash khi API lỗi hoặc chưa sẵn sàng.
- Service `ui` trong `docker-compose.yml` (profile `api`), tài liệu `docs/ui_demo.md`.

### Ngoài phạm vi
- Xác thực, phân quyền, lưu lịch sử người dùng, cơ sở dữ liệu riêng cho UI.
- Hiển thị cấu trúc 3D, đồ thị PPI tương tác, biểu đồ nâng cao.
- Deploy công khai, giới hạn tần suất request.
- Thay đổi API hoặc dữ liệu/model của [PPD-20](../PPD-20/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-20](../PPD-20/plan.md) | Đi trước | API `/health`, `/predict`, `/predict/structure`, `/protein/{id}/neighbors`, `/protein/{id}/cluster` |
| [PPD-12](../PPD-12/plan.md) | Đi trước | Dữ liệu Milvus Lite cho protein tương tự |
| [PPD-14](../PPD-14/plan.md) | Đi trước | Protein lân cận từ JanusGraph |
| [PPD-17](../PPD-17/plan.md) | Đi trước | Cụm Leiden và thống kê cụm |
| [PPD-19](../PPD-19/plan.md) | Đi trước | Predictions D/B cho nhãn GO |

## 4. Thiết kế

### 4.1 Kiến trúc

```
Trình duyệt → Streamlit UI (port 8501) → FastAPI (port 8000) → Milvus Lite / JanusGraph / DeepFRI
```

- UI chạy trong Docker cùng mạng với service `api`; trong container dùng `API_BASE_URL=http://api:8000`.
- Chạy local dùng `API_BASE_URL=http://127.0.0.1:8000`.
- UI không giữ trạng thái nghiệp vụ; mọi dữ liệu lấy từ API ở mỗi lần bấm nút.

### 4.2 Thành phần

| File | Nội dung |
| --- | --- |
| `ui/app.py` | Giao diện Streamlit: sidebar cấu hình, banner `/health`, 3 tab chính |
| `ui/api_client.py` | Hàm gọi API bằng `requests`: `health`, `predict`, `predict_structure`, `neighbors`, `cluster`; trả dữ liệu hoặc lỗi có `code`, `message` |
| `ui/Dockerfile` | Image Python 3.11 slim + Streamlit, chạy cổng 8501 |
| `ui/requirements.txt` | `streamlit>=1.38,<2`, `requests>=2.31,<3` |
| `ui/README.md` | Cách chạy local và Docker |
| `docs/ui_demo.md` | Hướng dẫn demo từng bước, kèm kịch bản demo và giới hạn |
| `processing/tests/test_ui.py` | Test client API và logic hiển thị (dùng HTTP giả, không cần API thật) |

### 4.3 Màn hình demo

Sidebar:
- Ô `API_BASE_URL` (mặc định `http://127.0.0.1:8000`).
- Trạng thái `/health`: `ok` / `unavailable`, số bản ghi Milvus, số protein JanusGraph.
- Nút kiểm tra lại `/health`.

Tab 1 — Theo UniProt ID:
- Nhập `uniprot_id` (ví dụ `P04637`), chọn `top_k` (1–100, mặc định 10).
- Nút "Dự đoán" gọi `POST /predict`.
- Hiển thị: `gene_name`, `model_version`, bảng GO (lọc theo namespace MF/BP/CC, sắp theo `score` giảm dần), bảng protein tương tự, thông tin cụm (kèm cảnh báo nếu `is_abnormal`).
- Nút "Xem lân cận" gọi `GET /protein/{id}/neighbors` với `hops` (1/2) và `limit` (1–100); bảng kết quả, danh sách rỗng hiển thị thông báo.

Tab 2 — Upload cấu trúc:
- Chọn file `.pdb` / `.cif` / `.mmcif`, `top_k`, tùy chọn `store=true` kèm `uniprot_id`.
- Nút "Dự đoán cấu trúc" gọi `POST /predict/structure` (form-data).
- Hiển thị: `filename`, `length`, `truncated`, `model_version`, `stored`, bảng GO và protein tương tự.
- Ghi chú trên giao diện: lần upload đầu có thể mất ~20 giây do nạp model DeepFRI; file tối đa 5 MB.

Tab 3 — Cụm Leiden:
- Nhập `uniprot_id`, nút "Xem cụm" gọi `GET /protein/{id}/cluster`.
- Hiển thị `cluster_id`, `size`, `density`, `n_disease_genes`, `disease_ratio`, `top_go_terms`, `degree`, `is_abnormal`, `reason`, `has_disease_gene`.

### 4.4 Xử lý lỗi trên UI

- API trả lỗi dạng `{"error": {"code": "...", "message": "..."}}`: hiển thị mã lỗi và thông điệp trong ô cảnh báo, không crash.
- Không kết nối được API hoặc timeout: hiển thị thông báo "API chưa sẵn sàng" kèm gợi ý kiểm tra `docker compose --profile api ps` và `/health`.
- Kiểm tra sơ bộ trước khi gửi: `uniprot_id` không rỗng, file đã chọn, `store=true` thì phải có `uniprot_id`; vẫn để API kiểm tra cuối cùng.
- Timeout mặc định 10 giây; riêng upload dùng timeout >= 120 giây (lần đầu nạp model) và có spinner.

### 4.5 Docker Compose

Thêm service `ui` vào `docker-compose.yml`:

```yaml
ui:
  build:
    context: .
    dockerfile: ui/Dockerfile
  profiles: ["api"]
  environment:
    API_BASE_URL: http://api:8000
  ports:
    - "8501:8501"
  depends_on:
    api:
      condition: service_healthy
```

- Kiểm tra healthcheck của `ui` qua `http://127.0.0.1:8501/_stcore/health` nếu Streamlit hỗ trợ ổn định; nếu không thì bỏ healthcheck của `ui` và ghi chú trong README.
- Không thêm volume dữ liệu cho UI.

## 5. Các bước triển khai

### Step 1 — Khung UI và client API
- [x] Tạo `ui/api_client.py` với các hàm gọi 5 endpoint của [PPD-20](../PPD-20/plan.md).
- [x] Chuẩn hóa lỗi: trả `ApiClientError(code, message, status)` cho lỗi HTTP và lỗi kết nối.
- [x] Tạo `ui/app.py` với cấu hình trang, sidebar, 3 tab rỗng.
- [x] Thêm `streamlit` và `requests` vào `ui/requirements.txt`.

### Step 2 — Tab theo UniProt ID
- [x] Form nhập `uniprot_id`, `top_k`; gọi `/predict`; hiển thị bảng GO theo từng namespace, bảng tương tự, thông tin cụm.
- [x] Form xem lân cận (`hops`, `limit`); gọi `/protein/{id}/neighbors`; xử lý danh sách rỗng.
- [x] Kiểm tra với `P04637` (cấu hình D, có cụm) và `A0A024RBG1` (cấu hình B, cụm `null`).

### Step 3 — Tab upload cấu trúc
- [x] Upload file `.pdb` / `.cif` / `.mmcif`, chọn `top_k`, tùy chọn `store=true` + `uniprot_id`.
- [x] Gọi `POST /predict/structure`; hiển thị `length`, `truncated`, `model_version`, `stored`, bảng GO và protein tương tự.
- [x] Thêm ghi chú thời gian nạp model lần đầu và spinner khi chờ.
- [x] Kiểm tra với file `.cif` thật và file rỗng/sai đuôi (hiển thị lỗi `INVALID_STRUCTURE_FILE`).

### Step 4 — Tab cụm Leiden và trạng thái API
- [x] Hiển thị banner `/health` ở sidebar; cập nhật khi bấm kiểm tra lại.
- [x] Form `uniprot_id` gọi `/protein/{id}/cluster`; hiển thị đầy đủ trường cụm và cảnh báo cụm bất thường.
- [x] Hiển thị lỗi theo mã (`PROTEIN_NOT_FOUND`, `CLUSTER_NOT_FOUND`, `INVALID_UNIPROT_ID`, `DEPENDENCY_UNAVAILABLE`, ...).

### Step 5 — Docker Compose và tài liệu
- [x] Thêm `ui/Dockerfile`, service `ui` vào `docker-compose.yml` (profile `api`).
- [ ] Chạy `docker compose --profile api up -d`, mở `http://127.0.0.1:8501` và kiểm tra cả 3 tab. (chưa chạy được: Docker daemon không chạy trên máy; đã kiểm tra `docker compose --profile api config --quiet` OK và chạy UI local)
- [x] Viết `ui/README.md` và `docs/ui_demo.md`: cách chạy, kịch bản demo, giới hạn dữ liệu demo 100 protein, thời gian upload.

### Step 6 — Kiểm thử
- [x] Test `api_client` với HTTP giả: gọi đúng URL, tham số, parse kết quả thành công.
- [x] Test lỗi HTTP 404/422/500/503 trả đúng `code`; test lỗi timeout/mất kết nối.
- [x] Test `store=true` thiếu `uniprot_id` bị chặn ở UI.
- [x] Chạy test không cần API thật: `cd processing && ../ingestion/.venv/Scripts/python.exe -m pytest tests/test_ui.py -q -W ignore`.
- [ ] Kiểm tra thủ công trên Docker: `/health` 503 (tắt JanusGraph) vẫn hiển thị banner lỗi, các tab không crash. (đã kiểm tra UI local với API thật khi JanusGraph tắt; chưa chạy trong Docker)

## 6. Kiểm thử và kiểm chứng

- `docker compose --profile api up -d` khởi động đủ `janusgraph`, `api`, `ui`; API và UI đều healthy (nếu UI có healthcheck).
- Mở `http://127.0.0.1:8501`, demo được luồng: `P04637` → GO + tương tự + cụm + lân cận; `A0A024RBG1` → cấu hình B; upload `pdb_9C5S.cif` → có GO.
- Lỗi API (`P09999`, file sai, API tắt) hiển thị rõ mã lỗi và thông điệp, UI không crash.
- Test `processing/tests/test_ui.py` chạy pass không cần mạng, không cần TensorFlow.
- Không ghi thêm dữ liệu vào Milvus khi demo upload (mặc định `store=false`).

## 7. Định nghĩa hoàn thành (DoD)

- [ ] UI chạy trong Docker Compose cùng API, truy cập được qua trình duyệt. (chưa kiểm tra trong Docker; UI đã chạy local ở `http://127.0.0.1:8501`)
- [x] Demo được dự đoán theo UniProt ID, upload cấu trúc, xem lân cận và cụm Leiden.
- [x] Hiển thị trạng thái API và mã lỗi rõ ràng, không crash khi API lỗi.
- [x] Có `ui/README.md`, `docs/ui_demo.md` với kịch bản demo và giới hạn.
- [ ] Test `test_ui.py` pass (23 test); chưa kiểm tra thủ công bằng Docker với dữ liệu demo 100 protein.

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Upload lần đầu chậm (~20 giây) | Tưởng UI bị treo | Spinner, ghi chú thời gian, timeout >= 120 giây |
| API chưa sẵn sàng khi mở UI | Trang lỗi | Banner `/health`, thử lại, thông báo hướng dẫn kiểm tra API |
| `api` restart hoặc chưa healthy | UI gọi lỗi kết nối | `depends_on: service_healthy`, bắt lỗi kết nối |
| File lớn hơn 5 MB | API trả 413 | Hiển thị mã `FILE_TOO_LARGE`, ghi chú giới hạn trước khi upload |
| Dữ liệu demo chỉ 100 protein | Nhiều ID không có | Ghi chú và gợi ý ID mẫu trên giao diện/tài liệu |
| Streamlit không có healthcheck ổn định | Compose báo lỗi | Chỉ thêm healthcheck nếu kiểm tra được; nếu không thì bỏ và ghi chú |

## 9. Câu hỏi mở

- Có cần nút tải kết quả (JSON/CSV) trên UI không?
- Có cần hiển thị sẵn danh sách 100 protein demo để chọn nhanh không?

## 10. Kết quả triển khai (PPD-21)

- Code UI: `ui/__init__.py`, `ui/api_client.py` (gọi 5 endpoint, chuẩn hóa lỗi `ApiClientError(code, message, status)`, kiểm tra form, timeout upload 120 giây), `ui/app.py` (3 tab + sidebar `/health`), `ui/Dockerfile`, `ui/requirements.txt` (`streamlit>=1.38,<2`, `requests>=2.31,<3`; đã cài Streamlit 1.68.0 vào venv local để kiểm tra), `ui/README.md`.
- Tài liệu demo: `docs/ui_demo.md` (kịch bản 5 bước, ID mẫu, lỗi, giới hạn, thời gian).
- `docker-compose.yml`: thêm service `ui` (profile `api`, port 8501, `API_BASE_URL=http://api:8000`, `depends_on` `api` healthy, healthcheck `/_stcore/health`).
- Test: `processing/tests/test_ui.py` — **23 passed** (sau review thêm test lỗi HTTP không phải JSON) (`cd processing && ../ingestion/.venv/Scripts/python.exe -m pytest tests/test_ui.py -q -W ignore`). Gồm test health 200/503, `/predict`, form upload (timeout 120 giây, `store=true/false`), lỗi 404/422/500/503/413, lỗi kết nối/timeout, JSON lỗi, lân cận/cụm, kiểm tra form upload và UniProt ID.
- Kiểm tra UI local: Streamlit chạy headless ở `127.0.0.1:8501`, `/_stcore/health` trả `200 ok`. `streamlit.testing.v1.AppTest` với API giả: dự đoán `P04637` (TP53, cấu hình D), lỗi `PROTEIN_NOT_FOUND` cho `P09999`, lân cận, cụm bất thường, cảnh báo form upload. `AppTest` với API thật chạy local (uvicorn, không có JanusGraph): `P04637` → cấu hình D, `A0A024RBG1` → cấu hình B, cụm Leiden, `/neighbors` trả lỗi `DEPENDENCY_UNAVAILABLE` hiển thị trên UI (không crash).
- `docker compose --profile api config --quiet` OK. **Chưa kiểm tra container runtime trong Docker** vì Docker daemon không chạy trên máy (`npipe:////./pipe/kiri` không kết nối được); cần chạy `docker compose --profile api up -d` và kiểm tra `http://127.0.0.1:8501` khi Docker bật.
- Hạn chế còn lại: chưa kiểm tra upload cấu trúc thật qua UI (local venv không có TensorFlow/DeepFRI; cần Docker hoặc môi trường có TF); phần form upload đã test bằng HTTP giả và API thật trả `DEPENDENCY_UNAVAILABLE`.

## 11. Review PR #27

- `ui/app.py`: gom đoạn hiển thị GO + protein tương tự dùng chung cho tab UniProt ID và tab upload vào `render_predictions`; lỗi API hiển thị bằng `str(ApiClientError)` (`MÃ_LỖI: thông điệp`).
- `ui/api_client.py`: cắt gọn thông điệp lỗi HTTP không có JSON (tối đa 500 ký tự, bỏ khoảng trắng thừa).
- `processing/tests/test_ui.py`: thêm test lỗi HTTP không phải JSON (503 với text) và kiểm tra `str(ApiClientError)`; **23 passed**.
- Tài liệu: sửa `ui/README.md` lệnh chạy local dùng `docker compose --profile api up -d api` để không trùng cổng 8501 với service `ui`; ghi chú trong `api/README.md` profile `api` gồm cả `ui`; sửa mục DoD trong plan cho khớp trạng thái chưa kiểm tra Docker.
- Kiểm tra lại: `pytest tests/test_ui.py` 23 passed; `py_compile` OK; `docker compose --profile api config --quiet` OK; `AppTest` với API giả (health, dự đoán thành công/lỗi 404, cụm bất thường) pass. Không bật Docker theo yêu cầu.
