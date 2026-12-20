# PPD-21 — Hướng dẫn demo UI

UI chạy tại `http://127.0.0.1:8501` (Streamlit) và gọi API PPD-20 tại `http://127.0.0.1:8000`.

## 1. Chuẩn bị

```bash
docker compose --profile api up -d
docker compose --profile api ps
```

Chờ `api` healthy (khoảng 5–8 giây sau restart, lâu hơn ở lần đầu), rồi mở `http://127.0.0.1:8501`.

Sidebar hiển thị:
- `API base URL` (mặc định `http://127.0.0.1:8000`; trong Docker là `http://api:8000`).
- Trạng thái `/health`: `API sẵn sàng` hoặc `API chưa sẵn sàng`, kèm trạng thái Milvus Lite (số bản ghi) và JanusGraph (số protein).
- Nút `Kiểm tra lại /health` để gọi lại ngay.

## 2. Kịch bản demo

### Bước 1 — Dự đoán theo UniProt ID

1. Tab `Theo UniProt ID`, nhập `P04637`, `top_k=10`, bấm `Dự đoán`.
2. Kỳ vọng: `TP53`, model `ablation-D-graphsage-0.1`; bảng GO chia 3 phần MF / BP / CC, sắp theo score giảm dần; bảng protein tương tự; thông tin cụm Leiden (cụm 0, cảnh báo cụm bất thường).
3. Nhập `A0A024RBG1`, bấm `Dự đoán`:
   - Protein ngoài đồ thị PPI dùng cấu hình B (`ablation-B-go-head-mlp-0.1`).
   - Phần cụm hiển thị `Protein không có trong bảng cụm Leiden.`
4. Nhập `P09999`, bấm `Dự đoán`: hiển thị lỗi `PROTEIN_NOT_FOUND: Protein P09999 was not found` (HTTP 404).

### Bước 2 — Protein lân cận

1. Ở phần `Protein lân cận (PPI)`, nhập `P04637`, chọn `hops=1`, `limit=5`, bấm `Xem lân cận`.
2. Kỳ vọng: bảng gồm `O15151` (MDM4), `O96017` (CHEK2), ... với score.
3. Với protein không có cạnh PPI: hiển thị thông báo danh sách rỗng, không lỗi.

### Bước 3 — Cụm Leiden

1. Tab `Cụm Leiden`, nhập `P04637`, bấm `Xem cụm`.
2. Kỳ vọng: `cluster_id=0`, `size=6`, `density=0.3333`, `n_disease_genes=3`, `disease_ratio=0.5`, cảnh báo cụm bất thường.
3. Nhập `A0A024RBG1`: hiển thị lỗi `CLUSTER_NOT_FOUND` (HTTP 404).

### Bước 4 — Upload cấu trúc

1. Tab `Upload cấu trúc`, chọn `ingestion/data/raw/P04637/pdb_9C5S.cif`, `top_k=5`, để trống `store`, bấm `Dự đoán cấu trúc`.
2. Lần đầu có thể chờ ~20 giây do nạp 3 model DeepFRI; các lần sau nhanh hơn.
3. Kỳ vọng: hiển thị tên file, số residue (`length`), `truncated`, `model_version`, `stored: False`; bảng GO và protein tương tự.
4. Chọn file sai đuôi hoặc file rỗng: UI báo lỗi trước khi gửi hoặc hiển thị `INVALID_STRUCTURE_FILE` (HTTP 422).
5. Chọn `store=true` nhưng để trống `uniprot_id`: UI báo `Cần nhập uniprot_id khi chọn store=true.`

### Bước 5 — Kiểm tra khi API lỗi

- Tắt JanusGraph hoặc API rồi bấm nút gọi API: UI hiển thị lỗi `DEPENDENCY_UNAVAILABLE` hoặc `API_UNAVAILABLE`, không bị treo/crash.
- Bấm `Kiểm tra lại /health` để cập nhật lại trạng thái sau khi bật API.

## 3. Giới hạn

- Dữ liệu demo: 100 protein, 300 bản ghi Milvus; protein ngoài đồ thị PPI (12/100) dùng cấu hình B và không có cụm Leiden.
- `top_k` và `limit`: 1–100; `hops`: 1 hoặc 2; file upload tối đa 5 MB; chuỗi dài hơn 1500 residue bị cắt.
- Thời gian tham khảo trên Docker: `/predict` ~0,03–0,34 giây; `/neighbors` ~0,34 giây; upload lần đầu ~21,5 giây, các lần sau ~0,8–9,7 giây.
- UI không lưu kết quả, không có đăng nhập, không hiển thị cấu trúc 3D.
- Lỗi API luôn hiển thị dạng `MÃ_LỖI: thông điệp` để đối chiếu bảng mã lỗi trong `docs/api_examples.md`.
