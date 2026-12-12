# PPD-9 — Chia train/val/test theo cụm 30% identity (MMseqs2)

**Epic:** PPD-1 (Data Ingestion) · **Nhãn:** `data`, `evaluation` · **Trạng thái:** To Do
**Phụ thuộc:** [PPD-6](../PPD-6/plan.md), [PPD-7](../PPD-7/plan.md), [PPD-8](../PPD-8/plan.md)
**Bàn giao cho:** [PPD-13](../PPD-13/plan.md), [PPD-16](../PPD-16/plan.md), [PPD-19](../PPD-19/plan.md)

## 1. Mục tiêu

Chia dữ liệu thành train/val/test theo cụm có identity >= 30% (MMseqs2). Toàn bộ protein trong một cụm nằm trong cùng một split. Mục đích là chặn rò rỉ dữ liệu: hai protein giống nhau không được nằm ở hai split khác nhau.

## 2. Phạm vi

### Trong phạm vi
- Chạy MMseqs2 `easy-cluster` trên `proteins.sequence`.
- Gán cụm vào split theo tỉ lệ mục tiêu (ví dụ 80/10/10) và theo tầng nhãn GO.
- Lưu Parquet trong `splits/` và bảng `splits` trong PostgreSQL.
- Ghi lại seed, phiên bản dữ liệu, phiên bản MMseqs2.
- Kích thước tập demo: 100 protein (quy mô crawl ở [PPD-5](../PPD-5/plan.md) mục 4.4). Dùng để chạy thử pipeline, không dùng để kết luận khoa học.

### Ngoài phạm vi
- Chuẩn hóa và lọc nhãn GO chi tiết → đặt trong ticket này nhưng chỉ ở mức lọc evidence code.
- Huấn luyện model → [PPD-13](../PPD-13/plan.md), [PPD-16](../PPD-16/plan.md).
- Tính metric → [PPD-18](../PPD-18/plan.md).

## 3. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-6](../PPD-6/plan.md) | Đi trước | `proteins`, `go_annotations` để chạy cluster và lọc nhãn |
| [PPD-7](../PPD-7/plan.md) | Đi trước | Chỉ giữ protein có cấu trúc parse được |
| [PPD-8](../PPD-8/plan.md) | Đi trước | Chỉ giữ protein có contact map hợp lệ |
| [PPD-13](../PPD-13/plan.md) | Đi sau | Dùng split làm nhãn train/val/test cho GO head |
| [PPD-16](../PPD-16/plan.md) | Đi sau | Dùng cùng split để so sánh GNN với baseline |
| [PPD-18](../PPD-18/plan.md) | Đi sau | Đọc bảng `splits` để tính metric theo split |
| [PPD-19](../PPD-19/plan.md) | Đi sau | Đọc trực tiếp bảng `splits` cho bảng ablation |

## 4. Thiết kế

### 4.1 Bảng `splits` (PostgreSQL và Parquet)
| Cột | Kiểu | Ghi chú |
| --- | --- | --- |
| `uniprot_id` | text, PK | |
| `cluster_id` | text | ID cụm do MMseqs2 gán |
| `split` | text | `train`, `val`, `test` |
| `dataset_version` | text | Ví dụ `v1.0` |
| `seed` | int | Seed dùng khi gán split |

### 4.2 Tham số MMseqs2
- `easy-cluster proteins.fasta clusters tmp --min-seq-id 0.3 -c 0.8 --cov-mode 0`.
- Ngưỡng 30% identity, coverage 80%, dùng chế độ coverage của target.
- Ghi lại phiên bản MMseqs2 và dòng lệnh vào file metadata.

### 4.3 Lọc nhãn GO
- Bỏ evidence code `IEA` (nếu chọn phương án chặt) và các nhãn không có bằng chứng thực nghiệm.
- Lưu quyết định vào cấu hình `label_filter.yaml` để tái tạo.
- Giữ `IPI` làm cờ riêng, có thể dùng cho ablation ở [PPD-19](../PPD-19/plan.md).

### 4.4 Gán split
- Sắp xếp cụm theo kích thước giảm dần để cân bằng.
- Gán cụm vào split theo tỉ lệ mục tiêu, có ràng buộc: mỗi namespace MF/BP/CC phải có đủ nhãn ở test.
- Không chuyển protein lẻ giữa các split sau khi đã gán cụm.

## 5. Các bước triển khai

### Step 1 — Chuẩn bị dữ liệu đầu vào
- [ ] Lấy tập protein demo (100 protein) có cấu trúc, sequence và ít nhất một nhãn GO.
- [ ] Xuất FASTA từ bảng `proteins`.
- [ ] Kiểm tra không có sequence rỗng hoặc trùng `uniprot_id`.

### Step 2 — Chạy MMseqs2
- [ ] Dựng image `mmseqs/mmseqs` trong Docker Compose.
- [ ] Chạy `easy-cluster` với tham số trong config.
- [ ] Parse `clusters.tsv`, kiểm tra mỗi `uniprot_id` có đúng một cụm.
- [ ] Ghi phiên bản MMseqs2 và thời gian chạy.

### Step 3 — Lọc nhãn GO
- [ ] Áp dụng `label_filter.yaml`, ghi số nhãn trước và sau khi lọc.
- [ ] Giữ protein không còn nhãn ở dạng loại khỏi train nhưng vẫn có thể ở test (ghi rõ quy tắc).
- [ ] Lưu bảng `go_annotations_filtered` dùng cho [PPD-13](../PPD-13/plan.md).

### Step 4 — Gán split
- [ ] Viết hàm `assign_splits(clusters, labels, ratios, seed)`.
- [ ] Kiểm tra tỉ lệ protein và tỉ lệ nhãn ở mỗi split.
- [ ] Cảnh báo nếu một namespace có dưới 20 protein ở test.
- [ ] Ghi kết quả vào Parquet `splits/` và bảng PostgreSQL `splits`.

### Step 5 — Kiểm tra chống rò rỉ
- [ ] Với mọi cặp protein khác split, chạy `mmseqs easy-search` kiểm tra không có cặp vượt 30% identity.
- [ ] Ghi báo cáo kiểm tra vào `splits/leakage_report.txt`.
- [ ] Dừng pipeline nếu phát hiện rò rỉ.

### Step 6 — Tái tạo
- [ ] Ghi `dataset_version`, `seed`, hash của input vào metadata.
- [ ] Chạy lại với cùng seed, so sánh checksum của `splits/`.
- [ ] Viết README mô tả cách tái tạo split.

## 6. Kiểm thử và kiểm chứng

- Kiểm tra mọi `uniprot_id` trong `splits` tồn tại trong `proteins`.
- Kiểm tra tổng số protein của ba split bằng tổng input.
- Kiểm tra phân bố nhãn GO theo namespace ở mỗi split.
- Kiểm tra rò rỉ bằng tìm kiếm độc lập, không chỉ dựa vào cụm.

## 7. Định nghĩa hoàn thành (DoD)

- [ ] Không có cặp protein giữa hai split vượt ngưỡng identity.
- [ ] Có báo cáo phân bố nhãn GO trên từng split.
- [ ] Split tái tạo được bằng cùng seed và phiên bản dữ liệu.
- [ ] Parquet trong `splits/` và bảng PostgreSQL `splits` khớp nhau.
- [ ] Bàn giao `dataset_version` cho [PPD-13](../PPD-13/plan.md), [PPD-16](../PPD-16/plan.md), [PPD-19](../PPD-19/plan.md).

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Cụm lớn chiếm một split | Lệch tỉ lệ | Gán theo cụm, chấp nhận lệch nhỏ, báo cáo rõ |
| Test quá ít nhãn | Metric không ổn định | Ràng buộc số nhãn tối thiểu theo namespace |
| Lọc evidence code quá chặt | Mất nhiều protein | So sánh hai phương án, ghi lại quyết định |
| MMseqs2 đổi tham số | Không tái tạo | Ghi dòng lệnh và version |

## 9. Câu hỏi mở

- Tỉ lệ split mục tiêu chính thức là bao nhiêu (80/10/10 hay 70/15/15)?
- Có loại hoàn toàn evidence code `IEA` không, hay chỉ hạ trọng số?
