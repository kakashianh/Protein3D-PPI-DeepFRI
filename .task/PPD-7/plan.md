# PPD-7 — Parse mmCIF thành bảng residue-level bằng PySpark

**Epic:** PPD-1 (Data Ingestion) · **Nhãn:** `data`, `spark` · **Trạng thái:** To Do
**Phụ thuộc:** [PPD-5](../PPD-5/plan.md), [PPD-6](../PPD-6/plan.md)
**Bàn giao cho:** [PPD-8](../PPD-8/plan.md), [PPD-11](../PPD-11/plan.md)
**Triển khai:** nhánh `feat/PPD-7-parse-cif`, package `processing/parse_cif/`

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
- [x] Tạo `processing/parse_cif/` với `parser.py`, `job.py`, `schema.py`.
- [x] Định nghĩa `StructType` cố định trong `schema.py`, không dùng infer schema.
- [x] Đọc danh sách file từ `protein_records` (PostgreSQL) thay vì quét ổ đĩa.
- [x] Tham số hóa: đường dẫn input, output, số partition, giới hạn file.

### Step 2 — Hàm parse một file
- [x] Viết `parse_cif(path) -> pandas.DataFrame` bằng Biotite, fallback Biopython khi lỗi.
- [x] Trích chain, residue, tọa độ Cα, B-factor, pLDDT từ `_atom_site` và `_bfactor`.
- [x] Chuẩn hóa ký tự lạ và residue modification về ký tự 1-letter chuẩn.
  - Ghi chú: MSE, SEP, TPO, PTR, KCX… có bảng riêng; còn lại dùng `biotite.one_letter_code`.
- [x] Trả về DataFrame rỗng nếu không có Cα, kèm lý do lỗi.

### Step 3 — Chạy song song bằng pandas UDF
- [ ] Dùng `mapInPandas` với batch size hợp lý (ví dụ 16–64 file).
  - Ghi chú: dùng `foreachPartition` để tự ghi Parquet bằng pyarrow. Spark local writer trên Windows cần `winutils.exe`; driver có thể không có. Cách này chạy được cả Windows và Linux.
- [x] Bọc mỗi file trong `try/except`, chỉ log lỗi, không raise.
- [x] Ghi file lỗi vào `processed/residues/_errors/` kèm traceback ngắn.
- [x] Cấu hình `spark.sql.shuffle.partitions` và bộ nhớ executor theo dữ liệu MVP.

### Step 4 — Join và kiểm tra với bảng `proteins`
- [x] Join theo `uniprot_id` để kiểm tra độ dài chuỗi khớp với `proteins.length`.
- [x] Báo cáo số protein lệch độ dài (do missing residue hoặc chain khác).
  - Ghi chú: ghi `proteins_with_mismatch` trong `_summary.json`.
- [x] Đánh dấu cờ `sequence_mismatch` để [PPD-8](../PPD-8/plan.md) bỏ qua khi cần.

### Step 5 — Kiểm thử
- [x] Unit test parser trên 3 file mẫu: PDB 1 chain, PDB nhiều chain, AlphaFold có pLDDT.
- [x] Test file lỗi (file rỗng, mmCIF thiếu `_atom_site`) trả về lỗi ghi log.
- [x] Kiểm tra schema output khớp `schema.py`.
- [x] Chạy thật trên toàn bộ MVP, ghi thời gian và số file lỗi.
  - Kết quả (tập demo 100 protein của [PPD-5](../PPD-5/plan.md)): 100 file, 100 ok, 0 lỗi, 32.564 residue, 139,7 giây, 63 protein có cờ `sequence_mismatch` (chain là đoạn cắt của protein).
  - Bug đã sửa: hàm `is_amino_acid` nhận nhầm chain RNA (mmCIF đặt tên nucleotide bằng 1 ký tự `A/C/G/U`) là amino acid, nên chain chọn có thể là RNA và không có Cα; giờ chỉ nhận tên 3 ký tự. Chọn chain cũng đổi sang ưu tiên chain có Cα. Nhờ vậy residue giảm từ 40.416 xuống 32.564 và 6 protein từng lỗi "0 residue(s) with a Cα atom" đã có contact map.

## 6. Kiểm thử và kiểm chứng

- [x] Với 1 protein, so sánh số residue và tọa độ Cα với kết quả đọc trực tiếp bằng PyMOL.
  - Ghi chú: chưa có PyMOL; so với Biopython đọc trực tiếp. P00533: 269 residue, chain A, tọa độ Cα đầu khớp.
- [x] Kiểm tra `residue_index` liên tục và `sequence` dựng lại khớp UniProt.
  - Ghi chú: `residue_index` chạy 1..N. Cả 2 file là đoạn cắt của protein nên cờ `sequence_mismatch` = true, đúng như thiết kế.
- [x] Kiểm tra pLDDT chỉ có giá trị với `source='alphafold'`.
  - Ghi chú: có unit test. Chưa có file AlphaFold thật để so sánh.

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Bảng `residues` phủ toàn bộ protein MVP parse được.
  - Ghi chú: chỉ có 2 protein tải về. Cần chạy PPD-5 trên toàn bộ MVP trước.
- [x] Có log file lỗi kèm lý do.
- [x] Schema rõ ràng, có unit test trên file mẫu.
- [x] Chạy lại được bằng một lệnh, không phụ thuộc thứ tự file.
  - Ghi chú: chạy 2 lần ra cùng 283 residue.
- [ ] Bàn giao schema và ý nghĩa cột cho [PPD-8](../PPD-8/plan.md) và [PPD-11](../PPD-11/plan.md).
  - Ghi chú: schema và ý nghĩa cột đã ghi trong `ingestion/README.md`; PPD-8 và PPD-11 chưa bắt đầu.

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
