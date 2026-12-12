# PPD-8 — dọn code chết + README

## Đã bỏ
- `processing/contact_map/cli.py`: `import os` và hằng `DEFAULT_DATABASE_URL` (không dùng ở đâu).
- `processing/contact_map/job.py`: biến `writer = pq.write_table(...)` và `del writer` — gọi thẳng `pq.write_table(...)`.

## README mới
`processing/contact_map/README.md` (tiếng Anh, giống `ingestion/README.md`):
- Cách cài, cách chạy (`python -m contact_map`, `--save-all-matrices`, `--json`), bảng cờ và giá trị mặc định.
- Input: bảng `residues` của PPD-7, quy tắc sort và bỏ residue thiếu Cα.
- Cây thư mục đầu ra.
- **Bảng cạnh**: `uniprot_id` string, `i` int32, `j` int32 (`j > i`), `distance` float64 (Å); mỗi cặp chỉ ghi một lần, không self-loop, `i`/`j` 0-based liên tục sau khi bỏ residue thiếu Cα, khớp với ma trận.
- **Ma trận `.npy`**: float32, `L x L`, đối xứng, nhị phân 0/1, đường chéo 1, hàng/cột `k` là residue `k` của bảng cạnh; kèm đoạn kiểm tra bằng NumPy.
- `_summary.json` và ý nghĩa cờ mật độ.
- Cách chạy test.

## Kiểm tra sau khi sửa
- `cd processing && pytest -q` → **40 passed** (47.7 s).
- `cd processing && python -m contact_map --save-all-matrices` → 2 protein, 283 residue, 2434 cạnh, bậc trung bình 17.201, 0 lỗi, 17.7 s. Số giống lần chạy trước khi dọn code, nên phần xoá không đổi hành vi.

## Git
- Commit `bfea1dd` trên nhánh `feat/PPD-8-contact-map-job`, đã push.
- PR #10 OPEN, đã cập nhật mô tả: https://github.com/kakashianh/Protein3D-PPI-DeepFRI/pull/10
- `.task/PPD-8/plan.md`: mục "Viết README mô tả định dạng cạnh và ma trận" đã đánh dấu xong.

## Còn lại của PPD-8
- Đối chiếu contact map với script gốc DeepFRI trên 1 protein mẫu.
- 3 contact map mẫu cho PPD-10 và danh sách protein hợp lệ cho PPD-9.
- Ước lượng thời gian chạy trên 100 protein (cần crawl thêm dữ liệu).
