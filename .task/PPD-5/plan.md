# PPD-5 — Crawler tải cấu trúc 3D (mmCIF) từ RCSB PDB và AlphaFold DB

**Epic:** PPD-1 (Data Ingestion) · **Nhãn:** `crawler`, `data` · **Trạng thái:** To Do
**Bàn giao cho:** [PPD-7](../PPD-7/plan.md), [PPD-8](../PPD-8/plan.md), [PPD-11](../PPD-11/plan.md)
**Triển khai:** nhánh `feat/PPD-5-structure-crawler`, PR #3 (chờ merge)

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

### 4.4 Quy mô crawl cho demo

Dự án chỉ để demo, nên chỉ crawl **100 protein**. Không crawl toàn bộ 20.429 protein human reviewed.

| Mức | Số protein | Raw ước lượng | Ghi chú |
| --- | --- | --- | --- |
| Demo (chốt) | 100 | khoảng 40 MB | Dùng cho [PPD-9](../PPD-9/plan.md), [PPD-13](../PPD-13/plan.md) |
| Mở rộng | 2.000–3.000 | 1–6 GB | Chỉ khi cần so sánh định lượng |
| Toàn bộ | 20.429 | 10–60 GB | Không làm trong demo |

- Dung lượng suy từ data hiện có: 2 file mmCIF, trung bình 0,4 MB/file. AlphaFold thường 1–3 MB/file.
- Chọn 100 protein đã có cấu trúc và ít nhất một nhãn GO, trải đều vài họ protein để demo có ý nghĩa.
- 100 protein là mức tối thiểu để chạy hết pipeline. Không dùng để kết luận về chất lượng model.
- Không crawl trên Colab. Crawl ở local, chỉ đưa file đã xử lý lên Colab.

## 5. Các bước triển khai

### Step 1 — Khung project và cấu hình
- [x] Tạo package `ingestion/structure_crawler/` với `client.py`, `pipeline.py`, `db.py`, `cli.py`.
- [x] Thêm `requirements.txt` (httpx, tenacity, psycopg, PyYAML, pytest). Không dùng pydantic.
- [x] Viết `config.yaml`: base URL, timeout, số worker, giới hạn rate, đường dẫn volume.
- [x] Đọc cấu hình qua biến môi trường, không hard-code.

### Step 2 — Truy vấn nguồn cấu trúc
- [x] Viết hàm `resolve_pdb(uniprot_id)` gọi RCSB Search API, sắp xếp theo độ phân giải, chọn entry tốt nhất.
- [x] Viết hàm `resolve_alphafold(uniprot_id)` gọi API prediction, lấy `cifUrl` và version hiện tại.
- [x] Ghi log lý do khi fallback từ PDB sang AlphaFold.
- [ ] Cache kết quả resolve để chạy lại không gọi API lặp lại.
  - Ghi chú: chưa làm. Chưa cần cho MVP; chạy lại đã bỏ qua protein đã tải.

### Step 3 — Downloader có retry và rate limit
- [x] Cài retry với backoff (tenacity), tối đa 3 lần, chỉ retry lỗi 5xx, 429 và timeout.
- [x] Giới hạn số request/giây theo khuyến nghị của RCSB (mặc định 5 req/s).
- [x] Tải về file tạm rồi `os.replace` để tránh file dở.
- [x] Tính `sha256` sau khi tải.
- [x] Kiểm tra file mmCIF hợp lệ sơ bộ (có block `data_`, có `_atom_site`).

### Step 4 — Ghi metadata và chống tải trùng (idempotent)
- [x] Tạo migration SQL cho bảng `protein_records`.
- [x] `INSERT ... ON CONFLICT (uniprot_id) DO UPDATE` khi ghi bản ghi mới.
- [x] Bỏ qua protein đã có `status='downloaded'` và file còn tồn tại với `sha256` khớp.
- [x] Ghi `failed` kèm `error` để lần chạy sau thử lại.
  - Ghi chú: lần chạy sau chỉ thử lại khi dùng `--retry-failed` hoặc file đã mất.

### Step 5 — CLI và đóng gói
- [x] Lệnh `python -m structure_crawler --input ids.csv --limit 100`.
- [x] Hỗ trợ `--retry-failed` để chỉ chạy lại bản ghi lỗi.
- [x] Dockerfile dựa trên image Python slim, chạy bằng user không phải root.
- [x] Thêm service vào `docker-compose.yml` cùng PostgreSQL và volume `data_volume`.
- [x] Thêm `--dry-run` để chạy không cần PostgreSQL.

### Step 6 — Kiểm thử
- [x] Unit test với HTTP mock cho 3 tình huống: có PDB, không có PDB, API lỗi.
- [x] Test idempotent: chạy 2 lần, số bản ghi và số file không tăng.
- [x] Chạy thật trên 20 UniProt ID mẫu, ghi lại thời gian và tỉ lệ thành công.
  - Ghi chú: gộp vào lần chạy 100 protein bên dưới.
- [x] Chạy đủ 100 protein của tập demo (mục 4.4), ghi thời gian và tỉ lệ thành công.
  - Danh sách ID: `.task/PPD-5/demo_ids_100.csv`. Cách chọn: join `interim/proteins` với `go_annotations`, chỉ lấy protein có ≥ 10 nhãn GO dương, độ dài 87–859, rồi lấy đều trên danh sách đã sắp xếp theo `uniprot_id`.
  - **Kết quả: 100/100 protein tải được, 0 lỗi.** Nguồn: 58 PDB, 42 AlphaFold. `protein_records` có 101 bản ghi `downloaded` vì còn P00533 của lần chạy trước. Raw: 138 MB file mmCIF.
  - Thời gian: lần 1 là 92 giây cho 100 protein (93 tải, 2 bỏ qua, 5 lỗi). Sửa 2 bug rồi chạy lại 92 giây, đủ 100/100. Lần 3: 0 tải, 100 bỏ qua, 3 giây (idempotent).
  - Bug đã sửa: (1) RCSB trả `204 No Content` khi không có PDB entry làm crawler crash vì `JSONDecodeError`; (2) kiểm tra mmCIF chỉ đọc 1 MB đầu nên từ chối file lớn 9–40 MB. Sửa trong `client.py`, thêm test cho 204 và test header dài. `pipeline.py` bắt thêm `ValueError` nên một protein lỗi chỉ ghi `status='failed'`, không làm hỏng cả batch.

## 6. Kiểm thử và kiểm chứng

- [x] Mở 5 file tải về bằng Biotite/PyMOL, kiểm tra không lỗi parse.
  - Kết quả: không có PyMOL; 100/100 file của tập demo parse được bằng Biotite ở [PPD-7](../PPD-7/plan.md), 0 file lỗi.
- [x] Đối chiếu số file trong `raw/` với số bản ghi `status='downloaded'`.
  - Kết quả: `raw/` có 101 file `.cif`, PostgreSQL có 101 bản ghi `downloaded`. Khớp.
- [ ] Kiểm tra log có ghi nguồn, ngày tải, phiên bản cho từng protein.
  - Ghi chú: log đã có nguồn và phiên bản; chưa có ngày tải trong dòng log.

## 7. Định nghĩa hoàn thành (DoD)

- [x] File gốc và metadata đầy đủ cho toàn bộ danh sách MVP.
  - Kết quả: 100/100 protein của tập demo có file trong `raw/` và bản ghi trong `protein_records`.
- [x] Có retry và rate limit theo API của RCSB/AlphaFold.
- [x] Chạy lại không tải trùng, kiểm tra qua `protein_records`.
  - Ghi chú: đã test bằng repository giả; chưa test với PostgreSQL thật.
- [x] Có log lỗi cho từng file thất bại.
- [x] Hướng dẫn chạy trong `README.md` của module.
- [x] Bàn giao danh sách `uniprot_id` đã tải cho [PPD-7](../PPD-7/plan.md).
  - Kết quả: danh sách ở `.task/PPD-5/demo_ids_100.csv`; [PPD-7](../PPD-7/plan.md) đã chạy trên đúng 100 protein này.

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| RCSB giới hạn request | Chậm, bị chặn | Rate limit, chạy theo batch, cache resolve |
| Một UniProt có nhiều PDB entry | Chọn sai cấu trúc | Quy tắc chọn rõ ràng, ghi `source_id` |
| AlphaFold đổi version model | Dữ liệu không tái tạo được | Lưu `source_version`, không tự nâng version |
| Volume bị xóa | Mất file, metadata lệch | Kiểm tra file tồn tại trước khi skip, có script tải lại |

## 9. Câu hỏi mở

- Có cần tải cả phức hợp (multi-chain) hay chỉ single chain?
- Volume khoảng 1 GB là đủ cho 100 protein demo (mục 4.4).
