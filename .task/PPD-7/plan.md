# PPD-7 — Parse mmCIF thành bảng residue-level bằng PySpark

**Epic:** PPD-1 (Data Ingestion) · **Nhãn:** `data`, `spark` · **Trạng thái:** To Do
**Phụ thuộc:** [PPD-5](../PPD-5/plan.md), [PPD-6](../PPD-6/plan.md)
**Bàn giao cho:** [PPD-8](../PPD-8/plan.md), [PPD-11](../PPD-11/plan.md)

## 1. Mục tiêu

Parse toàn bộ file mmCIF trong `raw/` thành một bảng residue-level thống nhất. Bảng này là nguồn duy nhất cho bước tính contact map và cho đầu vào DeepFRI.

Mỗi dòng là một residue, có tọa độ Cα, chuỗi, B-factor và pLDDT (với AlphaFold).

## 2. Phạm vi

### Trong phạm vi
- Đọc file mmCIF bằng Biotite/Biopython trong pandas UDF (`mapInPandas`).
- Sinh bảng `residues` dạng Parquet.
- Log file lỗi, không làm hỏng cả job.
- Unit test trên vài file mẫu.

### Ngoài phạm vi
- Tính contact map → [PPD-8](../PPD-8/plan.md).
- Lọc chuỗi, cắt domain, xử lý missing residue → ghi nhận, không xử lý ở đây.
- Chạy DeepFRI → [PPD-11](../PPD-11/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-5](../PPD-5/plan.md) | Đi trước | Đường dẫn file mmCIF, `source` (pdb/alphafold), `uniprot_id` |
| [PPD-6](../PPD-6/plan.md) | Đi trước | `proteins` để join theo `uniprot_id`, kiểm tra chuỗi khớp |
| [PPD-8](../PPD-8/plan.md) | Đi sau | Cần `residues` sắp xếp theo `residue_index` để tính khoảng cách |
| [PPD-11](../PPD-11/plan.md) | Đi sau | Cần `sequence` 1-letter và thứ tự residue khớp contact map |
| [PPD-9](../PPD-9/plan.md) | Song song | Chỉ dùng `uniprot_id` có trong bảng residue làm tập MVP |

## 4. Thiết kế

### 4.1 Bảng `residues` (Parquet, `processed/residues/`)
| Cột | Kiểu | Ghi chú |
| --- | --- | --- |
| `uniprot_id` | string | Khóa join với PPD-6 |
| `source` | string | `pdb` / `alphafold` |
| `source_id` | string | PDB ID hoặc mã model |
| `chain_id` | string | Chain chứa residue |
| `residue_index` | int | Thứ tự trong chuỗi, bắt đầu từ 1 |
| `residue_name` | string | 3-letter code |
| `residue_one_letter` | string | 1-letter code |
| `ca_x`, `ca_y`, `ca_z` | double | Tọa độ Cα (Å) |
| `b_factor` | double | B-factor từ mmCIF |
| `plddt` | double | pLDDT, null nếu là PDB |
| `is_missing_ca` | boolean | True nếu residue không có Cα |

Partition: `source=.../uniprot_id_prefix=...` để tránh quá nhiều file nhỏ.

### 4.2 Quy tắc parse
- Chỉ lấy chain có số residue lớn nhất khi một entry có nhiều chain (ghi log).
- Chỉ lấy model 1 với NMR hoặc file nhiều model.
- Giữ altloc có occupancy cao nhất.
- Sắp xếp `residue_index` theo thứ tự xuất hiện trong chuỗi, không theo `label_seq_id` thô.

## 5. Các bước triển khai

### Step 1 — Khung Spark job
- [ ] Tạo `processing/parse_cif/` với `parser.py`, `job.py`, `schema.py`.
- [ ] Định nghĩa `StructType` cố định trong `schema.py`, không dùng infer schema.
- [ ] Đọc danh sách file từ `protein_records` (PostgreSQL) thay vì quét ổ đĩa.
- [ ] Tham số hóa: đường dẫn input, output, số partition, giới hạn file.

### Step 2 — Hàm parse một file
- [ ] Viết `parse_cif(path) -> pandas.DataFrame` bằng Biotite, fallback Biopython khi lỗi.
- [ ] Trích chain, residue, tọa độ Cα, B-factor, pLDDT từ `_atom_site` và `_bfactor`.
- [ ] Chuẩn hóa ký tự lạ và residue modification về ký tự 1-letter chuẩn.
- [ ] Trả về DataFrame rỗng nếu không có Cα, kèm lý do lỗi.

### Step 3 — Chạy song song bằng pandas UDF
- [ ] Dùng `mapInPandas` với batch size hợp lý (ví dụ 16–64 file).
- [ ] Bọc mỗi file trong `try/except`, chỉ log lỗi, không raise.
- [ ] Ghi file lỗi vào `processed/residues/_errors/` kèm traceback ngắn.
- [ ] Cấu hình `spark.sql.shuffle.partitions` và bộ nhớ executor theo dữ liệu MVP.

### Step 4 — Join và kiểm tra với bảng `proteins`
- [ ] Join theo `uniprot_id` để kiểm tra độ dài chuỗi khớp với `proteins.length`.
- [ ] Báo cáo số protein lệch độ dài (do missing residue hoặc chain khác).
- [ ] Đánh dấu cờ `sequence_mismatch` để [PPD-8](../PPD-8/plan.md) bỏ qua khi cần.

### Step 5 — Kiểm thử
- [ ] Unit test parser trên 3 file mẫu: PDB 1 chain, PDB nhiều chain, AlphaFold có pLDDT.
- [ ] Test file lỗi (file rỗng, mmCIF thiếu `_atom_site`) trả về lỗi ghi log.
- [ ] Kiểm tra schema output khớp `schema.py`.
- [ ] Chạy thật trên toàn bộ MVP, ghi thời gian và số file lỗi.

## 6. Kiểm thử và kiểm chứng

- Với 1 protein, so sánh số residue và tọa độ Cα với kết quả đọc trực tiếp bằng PyMOL.
- Kiểm tra `residue_index` liên tục và `sequence` dựng lại khớp UniProt.
- Kiểm tra pLDDT chỉ có giá trị với `source='alphafold'`.

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Bảng `residues` phủ toàn bộ protein MVP parse được.
- [ ] Có log file lỗi kèm lý do.
- [ ] Schema rõ ràng, có unit test trên file mẫu.
- [ ] Chạy lại được bằng một lệnh, không phụ thuộc thứ tự file.
- [ ] Bàn giao schema và ý nghĩa cột cho [PPD-8](../PPD-8/plan.md) và [PPD-11](../PPD-11/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| mmCIF lỗi hoặc thiếu Cα | Mất protein | Log lỗi, cho phép chạy lại riêng danh sách lỗi |
| Nhiều chain | Nhầm residue | Quy tắc chọn chain, lưu `chain_id` |
| Nhiều file nhỏ gây chậm | Job chậm | Partition hợp lý, gộp output |
| pLDDT nằm ở cột B-factor | pLDDT null | Đọc `b_iso_or_equiv` khi `source='alphafold'` |

## 9. Câu hỏi mở

- Có cần giữ tất cả chain để xử lý phức hợp sau này không?
- Ngưỡng pLDDT tối thiểu để loại residue AlphaFold là bao nhiêu?
