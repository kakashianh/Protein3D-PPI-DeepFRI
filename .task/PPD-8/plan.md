# PPD-8 — Tính contact map Cα (< 10 Å) cho từng protein

**Epic:** PPD-1 (Data Ingestion) · **Nhãn:** `data`, `spark` · **Trạng thái:** To Do
**Phụ thuộc:** [PPD-7](../PPD-7/plan.md)
**Bàn giao cho:** [PPD-11](../PPD-11/plan.md), [PPD-15](../PPD-15/plan.md)

## 1. Mục tiêu

Với mỗi protein, tính contact map: hai residue được nối nếu khoảng cách giữa hai Cα nhỏ hơn 10 Å. Đây là cách DeepFRI xây dựng đồ thị residue, nên contact map phải khớp định dạng mà DeepFRI mong đợi.

## 2. Phạm vi

### Trong phạm vi
- Tính ma trận kề residue từ bảng `residues`.
- Chạy song song bằng pandas UDF.
- Lưu contact map dạng thưa (sparse) và ma trận đầy đủ khi cần.
- Kiểm tra đối xứng, đường chéo, và số cạnh trung bình.

### Ngoài phạm vi
- Tính khoảng cách giữa các nguyên tử khác ngoài Cα.
- Đồ thị PPI giữa protein → [PPD-14](../PPD-14/plan.md).
- Tạo đặc trưng node cho GNN → [PPD-15](../PPD-15/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-7](../PPD-7/plan.md) | Đi trước | Bảng `residues` có `ca_x`, `ca_y`, `ca_z`, `residue_index` |
| [PPD-11](../PPD-11/plan.md) | Đi sau | Contact map là đầu vào bắt buộc của DeepFRI |
| [PPD-10](../PPD-10/plan.md) | Hỗ trợ | Cần vài contact map mẫu để thử inference |
| [PPD-15](../PPD-15/plan.md) | Tham chiếu | Dùng cùng quy ước đánh số residue khi export đồ thị |
| [PPD-9](../PPD-9/plan.md) | Song song | Chỉ split protein đã có contact map hợp lệ |

## 4. Thiết kế

### 4.1 Định dạng lưu
**Bảng cạnh `contacts` (Parquet, `processed/contacts/`)**
| Cột | Kiểu | Ghi chú |
| --- | --- | --- |
| `uniprot_id` | string | |
| `i` | int | `residue_index` thứ nhất |
| `j` | int | `residue_index` thứ hai, `j > i` |
| `distance` | double | Khoảng cách Cα (Å) |

**Ma trận đầy đủ** (khi cần cho DeepFRI): lưu `.npy` (float32, shape `L x L`) trong `processed/contact_maps/{uniprot_id}.npy`.

### 4.2 Quy tắc tính
- Dùng khoảng cách Euclid giữa Cα, đơn vị Å.
- Ngưỡng mặc định 10.0 Å, đọc từ config.
- Bỏ residue có `is_missing_ca = true`.
- Không thêm cạnh self-loop vào bảng cạnh; ma trận đầy đủ đặt đường chéo = 1.

### 4.3 Hiệu năng
- Với `L <= 2000`, tính bằng NumPy broadcasting theo block để giới hạn RAM.
- Với `L > 2000`, dùng `scipy.spatial.cKDTree` để lấy cặp trong ngưỡng.
- Batch nhiều protein trong một pandas UDF để giảm overhead.

## 5. Các bước triển khai

### Step 1 — Hàm tính contact map
- [x] Tạo `processing/contact_map/` với `core.py`, `__init__.py` (`job.py`: xem ghi chú ở mục 10).
- [x] Viết `contact_map(coords, threshold) -> np.ndarray` bằng NumPy, có kiểm tra đầu vào.
- [x] Viết `edges_from_matrix(matrix) -> DataFrame` trả về cặp `i < j` (có thêm cột `distance` khi truyền ma trận khoảng cách).
- [x] Đảm bảo hàm thuần (pure), không đọc file, để dễ test.

### Step 2 — Chạy song song trên PySpark
- [x] Group bảng `residues` theo `uniprot_id`, sắp xếp theo `residue_index`.
- [x] Dùng `foreachPartition` (thay `applyInPandas`) trả về bảng cạnh; ghi Parquet partition theo prefix ID 2 ký tự.
- [x] Ghi ma trận `.npy` (float32, đường chéo 1) cho protein cần DeepFRI, có kiểm tra `L` khớp số residue.
- [x] Bọc lỗi từng protein, log vào `processed/contacts/_errors/`.

### Step 3 — Kiểm tra tính đúng
- [x] Test đối xứng: `M[i][j] == M[j][i]`.
- [x] Test đường chéo: `M[i][i] == 1` với ma trận đầy đủ.
- [x] Test ngưỡng: hai residue cách 9.9 Å có cạnh, 10.1 Å không có cạnh (đúng 10.0 Å vẫn có cạnh).
- [x] Test với protein nhỏ đã biết để so sánh số cạnh (chuỗi 10 residue, cách 3.8 Å → 17 cạnh; thêm test trên bảng `residues` thật nếu có).

### Step 4 — Thống kê và kiểm tra chất lượng
- [ ] Báo cáo phân bố số cạnh/residue và bậc trung bình của đồ thị.
- [ ] Đánh dấu protein có mật độ bất thường (quá thưa hoặc quá dày).
- [ ] Đối chiếu với thống kê contact map của DeepFRI trên cùng protein mẫu.

### Step 5 — Bàn giao
- [x] Viết README mô tả định dạng cạnh và ma trận (`processing/contact_map/README.md`).
- [ ] Cung cấp 3 contact map mẫu cho [PPD-10](../PPD-10/plan.md).
- [ ] Xác nhận danh sách protein có contact map hợp lệ cho [PPD-9](../PPD-9/plan.md).

## 6. Kiểm thử và kiểm chứng

- So sánh contact map của 1 protein với kết quả script gốc của DeepFRI.
- Kiểm tra tổng số cạnh không đổi khi chạy lại với cùng input.
- Kiểm tra thời gian chạy trên 100 protein để ước lượng cho toàn bộ MVP.

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Có bảng cạnh `contacts` cho toàn bộ protein parse được.
- [ ] Ma trận đối xứng, đường chéo đúng, ngưỡng 10 Å.
- [ ] Có kiểm tra trên vài protein mẫu.
- [ ] Có thống kê mật độ đồ thị.
- [ ] Bàn giao định dạng cho [PPD-11](../PPD-11/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Protein lớn gây tràn RAM | Job chết | Block tính toán hoặc KDTree |
| Thiếu Cα | Lệch chỉ số | Bỏ residue thiếu, ghi log |
| Khác quy ước với DeepFRI | Sai kết quả | Đối chiếu trên protein mẫu trước khi chạy batch |
| Nhiều file `.npy` | Chậm I/O | Chỉ lưu `.npy` cho protein cần, còn lại dùng bảng cạnh |

## 9. Quyết định cho câu hỏi mở

- **Có lưu `distance` làm trọng số cạnh không?** Có. Bảng cạnh `contacts` giữ cột `distance` (Å) cho mọi cạnh, nên không phải tính lại khi cần trọng số. Ma trận đầy đủ `.npy` vẫn nhị phân (0/1) để khớp định dạng DeepFRI; ai cần trọng số thì đọc `distance` từ bảng cạnh.
- **Có xử lý phức hợp nhiều chain không?** Không. Chỉ dùng chain dài nhất (chain có nhiều residue amino acid nhất), giống quy tắc chọn chain của PPD-7. Như vậy `residue_index` trong contact map khớp đúng bảng `residues`. Phức hợp nhiều chain để task sau.

## 10. Ghi chú triển khai

- Code: `processing/contact_map/core.py` (`contact_map`, `edges_from_matrix`, `distance_matrix`) và `processing/contact_map/__init__.py`.
- Test: `processing/tests/test_contact_map.py` — 17 test, chạy `cd processing && pytest -q` → 34 passed.
- Khoảng cách tính theo block (`block_size` mặc định 1024) bằng hằng đẳng thức `|a-b|^2 = |a|^2 + |b|^2 - 2ab`, nên không cần tạo mảng `(L, L, 3)` và không cần thêm scipy/KDTree. RAM tạm giữ ở mức `block_size x L`.
- `contact_map` nhận cặp cách đúng 10.0 Å (dùng `<=`), đường chéo luôn True.
- `job.py`: `JobSettings`, `read_residue_ids`, `run`. Spark chỉ nhận danh sách `uniprot_id`, mỗi partition đọc phần residue của mình bằng pyarrow filter rồi ghi Parquet (writer thuần Python vì Windows thiếu `winutils.exe`).
- Đầu ra: `processed/contacts/uniprot_id_prefix=<2 ký tự>/part-<uuid>.parquet` cột `uniprot_id, i, j, distance`; log lỗi `processed/contacts/_errors/part-*.jsonl`; thống kê mỗi protein `processed/contacts/_stats/part-*.jsonl`; tổng hợp `processed/contacts/_summary.json`; ma trận `processed/contact_maps/<uniprot_id>.npy`.
- **Quyết định:** `i`, `j` và ma trận `.npy` dùng chỉ số 0-based liên tục sau khi bỏ residue `is_missing_ca`, khớp nhau và khớp thứ tự node DeepFRI. Đánh số gốc vẫn còn trong bảng `residues` nếu cần đối chiếu.
- Mật độ bất thường: `mean_degree < min_degree` (mặc định 1.0) hoặc `> max_degree` (mặc định 50.0) thì protein vào `flagged_proteins` của `_summary.json`.
- Test job: `processing/tests/test_contact_map_job.py` — 6 test (ghi bảng cạnh, log lỗi, bỏ residue thiếu Cα, matrix `.npy`, cờ mật độ, danh sách ID). Toàn bộ `processing`: 40 passed.
- **Chạy thật trên tập demo 100 protein** (`python -m contact_map --ids-file ... --save-all-matrices`): 100/100 protein ok, 0 lỗi, 32.562 residue, 244.359 cạnh, bậc trung bình 15,0, 108,5 giây; 100 ma trận `.npy` (57 MB cùng ma trận cũ), `distance` 2,59–10,0 Å, 0 protein bị cờ mật độ.
- Chạy: `cd processing && python -m contact_map [--save-all-matrices] [--json]`. Cờ: `--residues`, `--output`, `--errors-dir`, `--matrices-dir`, `--matrix-ids-file`, `--save-all-matrices`, `--ids-file`, `--limit`, `--threshold`, `--min-degree`, `--max-degree`, `--partitions`, `--master`, `--driver-memory`, `--json`.
