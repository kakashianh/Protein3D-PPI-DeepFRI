# PPD-6 — Crawler lấy chuỗi, nhãn GO từ UniProt/GOA và PPI từ STRING

**Epic:** PPD-1 (Data Ingestion) · **Nhãn:** `crawler`, `data` · **Trạng thái:** To Do
**Bàn giao cho:** [PPD-7](../PPD-7/plan.md), [PPD-9](../PPD-9/plan.md), [PPD-13](../PPD-13/plan.md), [PPD-14](../PPD-14/plan.md)
**Triển khai:** nhánh `feat/PPD-6-annotation-crawler`, PR #5 (chờ merge)

## 1. Mục tiêu

Lấy ba nguồn dữ liệu cho tập protein human:
- Chuỗi amino acid từ UniProt.
- Nhãn GO kèm evidence code từ GOA.
- Cạnh PPI từ STRING, lọc `combined_score >= 700`.

Kết quả là ba bảng Parquet dùng chung cho nhánh cấu trúc ([PPD-7](../PPD-7/plan.md)), nhánh nhãn ([PPD-13](../PPD-13/plan.md)) và nhánh đồ thị ([PPD-14](../PPD-14/plan.md)).

## 2. Phạm vi

### Trong phạm vi
- Danh sách protein human (reviewed, có sequence).
- Bảng `proteins` (UniProt ID, sequence, length, gene name).
- Bảng `go_annotations` (UniProt ID, GO ID, namespace, evidence code, nguồn).
- Bảng `ppi_edges` (protein_a, protein_b, score, nguồn).
- Lưu Parquet trong volume Docker, thư mục `interim/`.

### Ngoài phạm vi
- Lọc evidence code và chuẩn hóa nhãn cuối cùng → thực hiện ở [PPD-9](../PPD-9/plan.md).
- Nạp PPI vào JanusGraph → [PPD-14](../PPD-14/plan.md).
- Tải cấu trúc 3D → [PPD-5](../PPD-5/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-5](../PPD-5/plan.md) | Song song | Danh sách UniProt ID chung, cùng nguồn tham chiếu |
| [PPD-7](../PPD-7/plan.md) | Đi sau | Join bảng residue với `proteins` theo `uniprot_id` |
| [PPD-9](../PPD-9/plan.md) | Đi sau | Chạy MMseqs2 trên `proteins.sequence`, lọc evidence code trong `go_annotations` |
| [PPD-13](../PPD-13/plan.md) | Đi sau | Dùng `go_annotations` đã lọc làm nhãn train |
| [PPD-14](../PPD-14/plan.md) | Đi sau | Dùng `ppi_edges` để nạp cạnh `INTERACTS_WITH` |
| [PPD-17](../PPD-17/plan.md) | Đi sau | Cần `ppi_edges` có trọng số để chạy Leiden |

## 4. Thiết kế

### 4.1 Nguồn dữ liệu
- **UniProt**: REST `https://rest.uniprot.org/uniprotkb/search?query=organism_id:9606 AND reviewed:true` hoặc file dump TSV. Mặc định dùng REST + pagination để dễ tái tạo.
- **GOA**: `https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN/goa_human.gaf.gz`.
- **STRING**: `https://string-db.org/api/tsv/network?identifiers=...&species=9606` hoặc file `9606.protein.links.v12.0.txt.gz` (khuyến nghị dùng file dump cho toàn bộ mạng).

### 4.2 Schema Parquet
**`proteins`**
| Cột | Kiểu |
| --- | --- |
| `uniprot_id` | string |
| `entry_name` | string |
| `gene_name` | string |
| `sequence` | string |
| `length` | int |

**`go_annotations`**
| Cột | Kiểu |
| --- | --- |
| `uniprot_id` | string |
| `go_id` | string |
| `go_name` | string |
| `namespace` | string (`MF`, `BP`, `CC`) |
| `evidence_code` | string (`EXP`, `IEA`, `IPI`, ...) |
| `qualifier` | string (`enables`, `involved_in`, `located_in`) |
| `source` | string (`GOA`, `UniProt`) |

**`ppi_edges`**
| Cột | Kiểu |
| --- | --- |
| `protein_a` | string |
| `protein_b` | string |
| `combined_score` | int (0–1000) |
| `source` | string (`STRING`) |

### 4.3 Thư mục
```
interim/proteins/part-*.parquet
interim/go_annotations/part-*.parquet
interim/ppi_edges/part-*.parquet
```

## 5. Các bước triển khai

### Step 1 — Chuẩn bị crawler
- [x] Tạo package `ingestion/annotation_crawler/` với `uniprot.py`, `goa.py`, `string.py`, `cli.py`.
- [x] Thêm cấu hình đường dẫn volume, URL nguồn, số trang tối đa.
- [x] Thêm cột `download_date` và `source_version` vào từng bảng để tái tạo dữ liệu.

### Step 2 — Crawl UniProt
- [x] Tải toàn bộ protein human reviewed, phân trang bằng cursor.
- [x] Trích `accession`, `id`, `gene name`, `sequence`, `length`.
- [x] Kiểm tra không có `uniprot_id` trùng và không có `sequence` rỗng.
- [ ] Ghi Parquet `proteins`, partition theo `length` bucket nếu file lớn.
  - Ghi chú: đã ghi Parquet, chia file theo 100.000 dòng. Chưa partition theo `length`.

### Step 3 — Crawl GOA
- [x] Tải file GAF, giải nén vào volume.
  - Ghi chú: giữ file `.gz` và đọc trực tiếp, không giải nén ra đĩa.
- [x] Parse GAF 2.2: bỏ dòng comment, đọc 17 cột.
- [x] Chỉ giữ dòng có `uniprot_id` nằm trong bảng `proteins`.
- [x] Tách `qualifier` có nhiều giá trị (ví dụ `NOT|involved_in`) thành cờ riêng.
  - Ghi chú: giữ nguyên chuỗi `qualifier` và thêm cột `is_negative`.
- [x] Tạo `go_name` và `namespace` từ file `go-basic.obo`.

### Step 4 — Crawl STRING
- [x] Tải file link `9606.protein.links` và file mapping `protein.aliases` (STRING ID → UniProt ID).
- [x] Map STRING protein ID sang UniProt ID, bỏ cặp không map được.
  - Ghi chú: một STRING ID có nhiều UniProt AC; ưu tiên AC có trong bảng `proteins`.
- [x] Lọc `combined_score >= 700`.
- [x] Chuẩn hóa cặp cạnh: `protein_a < protein_b` để tránh trùng chiều.
  - Ghi chú: gộp thêm cặp trùng sau khi map, giữ score cao nhất.
- [x] Loại self-loop.

### Step 5 — Kiểm tra chất lượng dữ liệu
- [x] Đếm số protein, số annotation, số cạnh; ghi vào file `interim/data_stats.json`.
- [x] Kiểm tra tỉ lệ evidence code `IEA` và `IPI` để chuẩn bị lọc ở [PPD-9](../PPD-9/plan.md).
- [x] Kiểm tra số protein trong `ppi_edges` có mặt trong `proteins`.
- [x] Viết báo cáo ngắn về phân bố nhãn GO theo namespace.

### Step 6 — Đóng gói và chạy lại
- [x] Dockerfile + service trong `docker-compose.yml`, dùng chung volume với [PPD-5](../PPD-5/plan.md).
- [x] Lệnh chạy lại một nguồn riêng: `--source uniprot|goa|string`, thêm `all`, `--limit`, `--refresh`.
- [x] Ghi `download_date` để biết dữ liệu cũ hay mới.

## 6. Kiểm thử và kiểm chứng

- [x] So sánh số protein với thống kê chính thức của UniProt human reviewed.
  - Kết quả: 20.429 protein, đúng bằng header `X-Total-Results` của UniProt.
- [x] Kiểm tra 5 protein quen thuộc (ví dụ TP53, BRCA1) có sequence và nhãn GO đúng.
  - Kết quả: TP53, BRCA1, EGFR, MDM2, GRB2 đều có sequence và nhãn GO (326–1053 nhãn).
- [x] Kiểm tra 5 cặp PPI đã biết có score >= 700.
  - Kết quả: TP53–MDM2, TP53–BRCA1, EGFR–GRB2, TP53–EP300, BRCA1–BARD1 đều có score 999.
- [x] Chạy lại lần 2 và so sánh checksum Parquet (phải ổn định khi cùng nguồn).
  - Kết quả: checksum giống nhau.

## 7. Định nghĩa hoàn thành (DoD)

- [x] Ba bảng Parquet đầy đủ và có cột evidence code.
- [x] Bảng PPI chỉ chứa cạnh score >= 700, không trùng, không self-loop.
- [x] Có báo cáo thống kê dữ liệu.
- [x] Chạy lại được bằng một lệnh, có ghi ngày tải.
- [ ] Bàn giao schema cho [PPD-9](../PPD-9/plan.md) và [PPD-14](../PPD-14/plan.md).
  - Ghi chú: schema đã ghi trong `ingestion/README.md`; chưa chốt với PPD-9 và PPD-14.

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| STRING ID không map được sang UniProt | Mất cạnh | Dùng file aliases chính thức, log tỉ lệ map |
| GOA quá lớn so với RAM | Job chết | Đọc theo chunk, lọc sớm theo danh sách protein |
| UniProt đổi release | Số liệu không tái tạo | Lưu `source_version` |
| Nhãn GO mất cân bằng | Model lệch | Báo cáo phân bố sớm cho [PPD-13](../PPD-13/plan.md) |

## 9. Câu hỏi mở

- Chỉ dùng protein reviewed hay gồm cả unreviewed?
- Có cần giữ nhãn `NOT` (negative annotation) không?
