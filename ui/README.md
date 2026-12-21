# PPD-21 — UI demo đơn giản

Giao diện Streamlit gọi API [PPD-20](../.task/PPD-20/plan.md) để demo dự đoán GO, protein tương tự, lân cận PPI, cụm Leiden, upload cấu trúc, và tab PPD-22 để demo độc tính protein, DTI và sàng lọc thuốc.

## Thành phần

- `ui/app.py`: giao diện 1 trang, 4 tab (Theo UniProt ID, Upload cấu trúc, Cụm Leiden, Thuốc & độc tính), sidebar hiển thị trạng thái `/health`.
- `ui/api_client.py`: gọi 5 endpoint PPD-20 và 3 endpoint PPD-22 (`/predict/toxicity`, `/predict/dti`, `/drugs/screen`; timeout sàng lọc 900 giây); chuẩn hóa lỗi thành `ApiClientError(code, message, status)`; kiểm tra form trước khi gửi.
- `ui/Dockerfile`, `ui/requirements.txt`: image Python 3.11 slim + Streamlit, chạy cổng 8501.
- Test: `processing/tests/test_ui.py` (HTTP giả, không cần API thật hay TensorFlow).

## Chạy local

Cài phụ thuộc UI (dùng chung venv với project):

```bash
ingestion/.venv/Scripts/python.exe -m pip install -r ui/requirements.txt
```

Cần API PPD-20 chạy trước (xem `api/README.md`). Chỉ bật service `api` để tránh trùng cổng 8501 với Streamlit local:

```bash
docker compose --profile api up -d api
ingestion/.venv/Scripts/python.exe -m streamlit run ui/app.py --server.address 127.0.0.1 --server.port 8501
```

Mở `http://127.0.0.1:8501`. Đổi API base URL ở sidebar nếu API chạy ở địa chỉ khác; biến môi trường `API_BASE_URL` đặt giá trị mặc định.

## Chạy bằng Docker Compose

Service `ui` thuộc profile `api`, chờ `api` healthy rồi mới chạy:

```bash
docker compose --profile api up -d
docker compose --profile api ps
```

- Mở `http://127.0.0.1:8501`.
- Trong container, UI gọi API qua `API_BASE_URL=http://api:8000`.
- Healthcheck của UI gọi `http://127.0.0.1:8501/_stcore/health`.
- Dừng: `docker compose --profile api down`.

## Giới hạn

- Dữ liệu demo gồm 100 protein; nên thử `P04637` (TP53, cấu hình D, có cụm) và `A0A024RBG1` (cấu hình B, cụm `null`).
- Upload nhận `.pdb`, `.cif`, `.mmcif`, tối đa 5 MB, cắt ở 1500 residue; lần upload đầu có thể mất ~20 giây do nạp 3 model DeepFRI.
- Upload không ghi vào Milvus trừ khi chọn `store=true` và nhập `uniprot_id`.
- UI không có xác thực, không lưu lịch sử, không hiển thị cấu trúc 3D.
- Tab **Thuốc & độc tính** cần API có model PPD-22 trong `models/therapeutics/` và Vina/Open Babel cho sàng lọc; mỗi thuốc docking mất ~55 giây, nên chọn 2–3 thuốc để demo nhanh.
- Sàng lọc thuốc ghi đè `results/therapeutics/screening_<UniProt>.csv` bằng kết quả lần chạy gần nhất.

## Kiểm thử

```bash
cd processing && ../ingestion/.venv/Scripts/python.exe -m pytest tests/test_ui.py -q -W ignore
```
