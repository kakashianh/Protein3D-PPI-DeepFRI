# PPD-5 — Crawler tải cấu trúc 3D (mmCIF) từ RCSB PDB và AlphaFold DB

**Epic:** PPD-1 (Data Ingestion) · **Nhãn:** `crawler`, `data` · **Trạng thái:** To Do
**Bàn giao cho:** [PPD-7](../PPD-7/plan.md), [PPD-8](../PPD-8/plan.md), [PPD-11](../PPD-11/plan.md)

## 1. Mục tiêu

Tải tự động file mmCIF cho danh sách UniProt ID (human). Ưu tiên cấu trúc thực nghiệm từ RCSB PDB. Nếu không có, fallback sang mô hình dự đoán của AlphaFold DB.

Kết quả của ticket này là đầu vào bắt buộc cho bước parse cấu trúc ở [PPD-7](../PPD-7/plan.md) và cho tính contact map ở [PPD-8](../PPD-8/plan.md).

## 2. Phạm vi

### Trong phạm vi
- Crawler chạy dạng CLI/Docker job, nhận danh sách UniProt ID hoặc file CSV.
- Tải mmCIF từ RCSB PDB, fallback AlphaFold DB.
- Lưu file gốc vào `raw/` theo UniProt ID.
- Lưu metadata vào PostgreSQL, bảng `protein_records`.
- Retry, rate limit, chạy lại không tải trùng.

### Ngoài phạm vi
- Lấy chuỗi amino acid và nhãn GO → [PPD-6](../PPD-6/plan.md).
- Parse mmCIF thành bảng residue → [PPD-7](../PPD-7/plan.md).
- Chuẩn hóa, join, split dữ liệu → [PPD-9](../PPD-9/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-6](../PPD-6/plan.md) | Song song | Danh sách UniProt ID human làm đầu vào cho crawler |
| [PPD-7](../PPD-7/plan.md) | Đi sau | Đọc file trong `raw/` và bảng `protein_records` |
| [PPD-8](../PPD-8/plan.md) | Đi sau | Dùng bảng residue do PPD-7 tạo, không đọc trực tiếp mmCIF |
| [PPD-11](../PPD-11/plan.md) | Đi sau | Cần `structure_source` (PDB/AlphaFold) để chọn cách xử lý pLDDT |
| [PPD-10](../PPD-10/plan.md) | Hỗ trợ | Cấu trúc mẫu để chạy inference DeepFRI |

## 4. Thiết kế

### 4.1 Nguồn dữ liệu và API
- **RCSB PDB**: `https://data.rcsb.org/rest/v1/core/entry/{pdb_id}` cho metadata; file mmCIF từ `https://files.rcsb.org/download/{pdb_id}.cif`.
- **Map UniProt → PDB**: `https://data.rcsb.org/rest/v1/core/uniprot/{uniprot_id}`.
- **AlphaFold DB**: `https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.cif`.
- Chọn PDB entry khi có nhiều: ưu tiên độ phân giải tốt nhất, sau đó độ phủ chuỗi cao nhất.

### 4.2 Thư mục lưu trữ (Docker volume `data_volume`)
```
raw/{uniprot_id}/{source}_{pdb_id|model_version}.cif
raw/{uniprot_id}/manifest.json
```

### 4.3 Bảng `protein_records` (PostgreSQL)
| Cột | Kiểu | Ghi chú |
| --- | --- | --- |
| `uniprot_id` | text, PK | Mã UniProt |
| `source` | text | `pdb` hoặc `alphafold` |
| `source_id` | text | PDB ID hoặc mã model AlphaFold |
| `source_version` | text | Model version, ngày release entry |
| `file_path` | text | Đường dẫn tương đối trong volume |
| `file_sha256` | text | Kiểm tra toàn vẹn |
| `status` | text | `pending`, `downloaded`, `failed`, `skipped` |
| `attempts` | int | Số lần thử |
| `error` | text | Thông báo lỗi gần nhất |
| `downloaded_at` | timestamptz | Ngày tải |
| `updated_at` | timestamptz | Ngày cập nhật trạng thái |

Index: `(status)`, `(source)`.

## 5. Các bước triển khai

### Step 1 — Khung project và cấu hình
- [ ] Tạo package `ingestion/structure_crawler/` với `client.py`, `pipeline.py`, `db.py`, `cli.py`.
- [ ] Thêm `pyproject.toml` hoặc `requirements.txt` (httpx, tenacity, psycopg, pydantic).
- [ ] Viết `config.yaml`: base URL, timeout, số worker, giới hạn rate, đường dẫn volume.
- [ ] Đọc cấu hình qua biến môi trường, không hard-code.

### Step 2 — Truy vấn nguồn cấu trúc
- [ ] Viết hàm `resolve_pdb(uniprot_id)` gọi RCSB UniProt API, chọn entry tốt nhất.
- [ ] Viết hàm `resolve_alphafold(uniprot_id)` kiểm tra sự tồn tại của file model.
- [ ] Ghi log lý do khi fallback từ PDB sang AlphaFold.
- [ ] Cache kết quả resolve để chạy lại không gọi API lặp lại.

### Step 3 — Downloader có retry và rate limit
- [ ] Cài retry với backoff (tenacity), tối đa 3 lần, chỉ retry lỗi 5xx và timeout.
- [ ] Giới hạn số request/giây theo khuyến nghị của RCSB.
- [ ] Tải về file tạm rồi `os.replace` để tránh file dở.
- [ ] Tính `sha256` sau khi tải.
- [ ] Kiểm tra file mmCIF hợp lệ sơ bộ (có block `data_`, có `_atom_site`).

### Step 4 — Ghi metadata và chống tải trùng (idempotent)
- [ ] Tạo migration SQL cho bảng `protein_records`.
- [ ] `INSERT ... ON CONFLICT (uniprot_id) DO UPDATE` chỉ khi `status != 'downloaded'` hoặc version đổi.
- [ ] Bỏ qua protein đã có `status='downloaded'` và file còn tồn tại với `sha256` khớp.
- [ ] Ghi `failed` kèm `error` để lần chạy sau thử lại.

### Step 5 — CLI và đóng gói
- [ ] Lệnh `python -m structure_crawler --input ids.csv --limit 100`.
- [ ] Hỗ trợ `--retry-failed` để chỉ chạy lại bản ghi lỗi.
- [ ] Dockerfile dựa trên image Python slim, chạy bằng user không phải root.
- [ ] Thêm service vào `docker-compose.yml` cùng PostgreSQL và volume `data_volume`.

### Step 6 — Kiểm thử
- [ ] Unit test với HTTP mock cho 3 tình huống: có PDB, không có PDB, API lỗi.
- [ ] Test idempotent: chạy 2 lần, số bản ghi và số file không tăng.
- [ ] Chạy thật trên 20 UniProt ID mẫu, ghi lại thời gian và tỉ lệ thành công.

## 6. Kiểm thử và kiểm chứng

- Mở 5 file tải về bằng Biotite/PyMOL, kiểm tra không lỗi parse.
- Đối chiếu số file trong `raw/` với số bản ghi `status='downloaded'`.
- Kiểm tra log có ghi nguồn, ngày tải, phiên bản cho từng protein.

## 7. Định nghĩa hoàn thành (DoD)

- [ ] File gốc và metadata đầy đủ cho toàn bộ danh sách MVP.
- [ ] Có retry và rate limit theo API của RCSB/AlphaFold.
- [ ] Chạy lại không tải trùng, kiểm tra qua `protein_records`.
- [ ] Có log lỗi cho từng file thất bại.
- [ ] Hướng dẫn chạy trong `README.md` của module.
- [ ] Bàn giao danh sách `uniprot_id` đã tải cho [PPD-7](../PPD-7/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| RCSB giới hạn request | Chậm, bị chặn | Rate limit, chạy theo batch, cache resolve |
| Một UniProt có nhiều PDB entry | Chọn sai cấu trúc | Quy tắc chọn rõ ràng, ghi `source_id` |
| AlphaFold đổi version model | Dữ liệu không tái tạo được | Lưu `source_version`, không tự nâng version |
| Volume bị xóa | Mất file, metadata lệch | Kiểm tra file tồn tại trước khi skip, có script tải lại |

## 9. Câu hỏi mở

- Có cần tải cả phức hợp (multi-chain) hay chỉ single chain?
- Có giới hạn dung lượng volume cho MVP không?
