# PPD-9 — Chia train/val/test theo cụm 30% identity (MMseqs2)

**Epic:** PPD-1 (Data Ingestion) · **Nhãn:** `data`, `evaluation` · **Trạng thái:** Xong trên tập demo 100 protein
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
- [x] Lấy tập protein demo (100 protein) có cấu trúc, sequence và ít nhất một nhãn GO.
  - Kết quả: 100 protein, dùng danh sách `.task/PPD-5/demo_ids_100.csv`; cả 100 protein đã có cấu trúc parse được và contact map hợp lệ.
- [x] Xuất FASTA từ bảng `proteins`.
  - Kết quả: `processed/splits/proteins.fasta`, 100 chuỗi.
- [x] Kiểm tra không có sequence rỗng hoặc trùng `uniprot_id`.
  - Kết quả: `write_fasta` bỏ chuỗi rỗng; `load_proteins` bỏ bản ghi trùng; job dừng nếu FASTA rỗng. Không có chuỗi rỗng, không có ID trùng.

### Step 2 — Chạy MMseqs2
- [x] Dựng image `mmseqs/mmseqs` trong Docker Compose.
  - Kết quả: dùng image chính thức `ghcr.io/soedinglab/mmseqs2`, thêm service `mmseqs` (profile `tools`) vào `docker-compose.yml`. Job gọi `docker run` và mount `ingestion/data` vào `/data`; vẫn chạy được binary ngoài bằng `--mmseqs`.
- [x] Chạy `easy-cluster` với tham số trong config.
  - Kết quả: `easy-cluster proteins.fasta clusters tmp --min-seq-id 0.3 -c 0.8 --cov-mode 0` cho **99 cụm từ 100 protein**. Chỉ một cụm có 2 protein (O95989); 98 cụm còn lại chỉ có 1 protein.
- [x] Parse `clusters.tsv`, kiểm tra mỗi `uniprot_id` có đúng một cụm.
  - Kết quả: `parse_clusters` báo lỗi khi một ID nằm trong hai cụm; job dừng khi có ID không có cụm. Cả 100 ID có đúng một cụm.
- [x] Ghi phiên bản MMseqs2 và thời gian chạy.
  - Kết quả: phiên bản `ae60ef6964f3de689139bcfe290d9fad18f70b06`; dòng lệnh đầy đủ và thời gian từng bước trong `metadata.json`. Thời gian cluster: 18,1 giây.

### Step 3 — Lọc nhãn GO
- [x] Áp dụng `label_filter.yaml`, ghi số nhãn trước và sau khi lọc.
  - Kết quả: lọc bỏ evidence code `IEA`, còn **4.651 nhãn** (trước lọc 5.633). Cấu hình lưu ở `processed/splits/label_filter.yaml`.
- [x] Giữ protein không còn nhãn ở dạng loại khỏi train nhưng vẫn có thể ở test (ghi rõ quy tắc).
  - Quy tắc: cụm mà không còn protein nào có nhãn thì chuyển nguyên cụm từ `train` sang `val` (`move_unlabeled_clusters`), nên cụm vẫn nằm trong một split. Với tập demo, cả 100 protein còn nhãn sau lọc nên không cụm nào bị chuyển (0 cụm).
- [x] Lưu bảng `go_annotations_filtered` dùng cho [PPD-13](../PPD-13/plan.md).
  - Kết quả: `processed/splits/go_annotations_filtered.parquet`, có thêm cột `ipi_flag` cho ablation của [PPD-19](../PPD-19/plan.md). Nhãn `IPI` được giữ lại.

### Step 4 — Gán split
- [x] Viết hàm `assign_splits(clusters, labels, ratios, seed)`.
  - Kết quả: cụm xếp theo kích thước giảm dần (cụm cùng kích thước xáo bằng `seed`), mỗi cụm vào split đang thiếu nhiều protein nhất so với tỉ lệ mục tiêu. Hàm nằm ở `processing/data_split/core.py`.
- [x] Kiểm tra tỉ lệ protein và tỉ lệ nhãn ở mỗi split.
  - Kết quả: **train 80 / val 10 / test 10 protein**, đúng tỉ lệ 80/10/10. Nhãn: train 1.129, val 179, test 113 (theo `label_distribution.json`).
- [x] Cảnh báo nếu một namespace có dưới 20 protein ở test.
  - Kết quả: test có 9 protein MF, 10 protein BP, 10 protein CC, nên job in cảnh báo cho cả ba namespace. Đây là giới hạn của tập demo 100 protein, không phải lỗi.
- [x] Ghi kết quả vào Parquet `splits/` và bảng PostgreSQL `splits`.
  - Kết quả: `processed/splits/splits.parquet` 100 dòng, bảng `splits` trong PostgreSQL 100 dòng với `dataset_version='v1.0-demo100'`. Đã đối chiếu: số dòng và số protein mỗi split khớp nhau.

### Step 5 — Kiểm tra chống rò rỉ
- [x] Với mọi cặp protein khác split, chạy `mmseqs easy-search` kiểm tra không có cặp vượt 30% identity.
  - Kết quả: tìm kiếm ba cặp `val`/`test` với `train` và `test` với `val`: 10 alignment, **0 cặp vượt 30% identity và 80% coverage**.
- [x] Ghi báo cáo kiểm tra vào `splits/leakage_report.txt`.
  - Kết quả: file có số alignment từng cặp và danh sách cặp vượt ngưỡng (rỗng).
- [x] Dừng pipeline nếu phát hiện rò rỉ.
  - Kết quả: CLI trả mã 1 khi có rò rỉ; cờ `--allow-leak` chỉ để chạy lại khi đã biết. Lần chạy này không có rò rỉ nên không phải dùng cờ.

### Step 6 — Tái tạo
- [x] Ghi `dataset_version`, `seed`, hash của input vào metadata.
  - Kết quả: `metadata.json` có `dataset_version`, `seed`, `ratios`, phiên bản và dòng lệnh MMseqs2, SHA-256 của `proteins.fasta` và `splits.parquet`, cùng `split_checksum`.
- [x] Chạy lại với cùng seed, so sánh checksum của `splits/`.
  - Kết quả: hai lần chạy liên tiếp cho cùng checksum `447c27d74fd3ef6537c55b8abc589de9f9435fa1b38b25ee67a9b767d0fc7734`.
- [x] Viết README mô tả cách tái tạo split.
  - Kết quả: `processing/data_split/README.md`.

## 6. Kiểm thử và kiểm chứng

- Kiểm tra mọi `uniprot_id` trong `splits` tồn tại trong `proteins`.
- Kiểm tra tổng số protein của ba split bằng tổng input.
- Kiểm tra phân bố nhãn GO theo namespace ở mỗi split.
- Kiểm tra rò rỉ bằng tìm kiếm độc lập, không chỉ dựa vào cụm.

## 7. Định nghĩa hoàn thành (DoD)

- [x] Không có cặp protein giữa hai split vượt ngưỡng identity.
  - Kết quả: 0 cặp (xem `leakage_report.txt`).
- [x] Có báo cáo phân bố nhãn GO trên từng split.
  - Kết quả: `processed/splits/label_distribution.json`.
- [x] Split tái tạo được bằng cùng seed và phiên bản dữ liệu.
  - Kết quả: hai lần chạy cho cùng `split_checksum`.
- [x] Parquet trong `splits/` và bảng PostgreSQL `splits` khớp nhau.
  - Kết quả: 100 dòng mỗi bên, cùng số protein mỗi split.
- [x] Bàn giao `dataset_version` cho [PPD-13](../PPD-13/plan.md), [PPD-16](../PPD-16/plan.md), [PPD-19](../PPD-19/plan.md).
  - Kết quả: dùng `dataset_version='v1.0-demo100'` cho tập demo.

## 8. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| Cụm lớn chiếm một split | Lệch tỉ lệ | Gán theo cụm, chấp nhận lệch nhỏ, báo cáo rõ |
| Test quá ít nhãn | Metric không ổn định | Ràng buộc số nhãn tối thiểu theo namespace |
| Lọc evidence code quá chặt | Mất nhiều protein | So sánh hai phương án, ghi lại quyết định |
| MMseqs2 đổi tham số | Không tái tạo | Ghi dòng lệnh và version |

## 9. Câu hỏi mở

- **Tỉ lệ split:** chọn 80/10/10 (train/val/test). Đây là mặc định; đổi bằng `--ratios`. Với tập demo, test chỉ có 10 protein nên metric sẽ dao động mạnh.
- **Evidence code `IEA`:** loại hoàn toàn. `IPI` vẫn giữ và có cờ `ipi_flag` để ablation ở [PPD-19](../PPD-19/plan.md).

## 10. Ghi chú triển khai

- Code: `processing/data_split/` gồm `core.py` (thuần Python), `job.py`, `cli.py`.
- Test: `processing/tests/test_data_split.py` và `processing/tests/test_data_split_job.py`.
- Đầu ra: `ingestion/data/processed/splits/` gồm `proteins.fasta`, `splits.parquet`, `go_annotations_filtered.parquet`, `label_filter.yaml`, `label_distribution.json`, `leakage_report.txt`, `metadata.json`, `mmseqs/clusters_cluster.tsv`.
- Chạy thật: `cd processing && python -m data_split --ids-file ../ingestion/data/demo_ids_100.csv --dataset-version v1.0-demo100`.
- Thời gian lần chạy cuối 27,8 giây (tính cả kiểm tra rò rỉ): nạp FASTA 0,1 giây, cluster 10,9 giây (lần đầu 18,1 giây vì phải tải dữ liệu vào container), lọc nhãn 0,5 giây, gán split 0,03 giây, ghi PostgreSQL 0,6 giây, kiểm tra rò rỉ 15,7 giây.
- Lưu ý: image MMseqs2 đã đặt `mmseqs` làm entry point, nên lệnh Docker không thêm chữ `mmseqs` lần nữa.
- Đọc file ID bỏ qua dòng header `uniprot_id` để không sinh ra một ID giả.
