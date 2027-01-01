# PPD-23 — Làm lại bố cục, đồ họa và chữ trên UI demo

**Epic:** PPD-4 (Evaluation & Serving) / UI demo · **Nhãn:** `ui`, `demo` · **Trạng thái:** Planned
**Phụ thuộc:** [PPD-21](../PPD-21/plan.md), [PPD-20](../PPD-20/plan.md), [PPD-22](../PPD-22/plan.md)
**Bàn giao:** UI Streamlit (`ui/app.py`) có bố cục logic, có biểu đồ, chữ gọn và đúng tiếng Việt.
**Nhánh:** `feat/PPD-23-ui-polish` (tạo từ `main` sau khi PR #29, #30 đã merge, `fe7bd81`)

## 1. Mục tiêu

Người dùng xem UI và thấy 3 vấn đề:
- **Bố cục chưa logic:** các chức năng liên quan bị tách rời hoặc nhồi chung một chỗ; cùng một ô nhập bị lặp nhiều lần.
- **Đồ họa còn đơn giản:** chỉ có bảng và ô số, không có biểu đồ nên khó nhìn kết quả.
- **Chữ thừa, không liên quan:** UI còn mã ticket nội bộ (`PPD-20`, `PPD-22`), tên endpoint, tên model, tham số kỹ thuật (`top_k`, `hops`, `limit`, `store=true`, `refresh`), ghi chú nội bộ (cấu hình D/B, cụm `null`, đường dẫn file).

Mục tiêu: sửa cả 3 điểm trên trong `ui/app.py` (và `ui/api_client.py` nếu cần nhãn), **không đổi API, dữ liệu hay model**.

## 2. Phạm vi

### Trong phạm vi
- Sắp xếp lại tab, gom chức năng theo việc người dùng muốn làm.
- Thêm biểu đồ bằng thành phần có sẵn của Streamlit (`st.bar_chart`, `st.progress`, `st.metric`) — không thêm thư viện mới.
- Viết lại toàn bộ chữ hiển thị: tiếng Việt, ngắn, bỏ mã ticket/tên endpoint/tên model/tham số kỹ thuật.
- Bỏ các chỗ lặp ô nhập, gom gợi ý mẫu vào một chỗ trong sidebar.
- Cập nhật test `processing/tests/test_ui.py`, `ui/README.md`, `docs/ui_demo.md`.
- Thử thật bằng `streamlit.testing.v1.AppTest` và mở Streamlit local để xem giao diện.

### Ngoài phạm vi
- Không đổi endpoint, schema, model, dữ liệu, ngưỡng.
- Không thêm xem cấu trúc 3D, không thêm thư viện JS/Plotly, không thêm đăng nhập, không thêm lịch sử.
- Không đổi cách API trả kết quả (ví dụ `model_version` vẫn có trong dữ liệu, chỉ không hiển thị lên UI).

## 3. Hiện trạng và vấn đề cụ thể (đối chiếu `ui/app.py`)

### 3.1 Bố cục
| Hiện tại | Vấn đề | Hướng sửa |
| --- | --- | --- |
| 4 tab: `Theo UniProt ID`, `Upload cấu trúc`, `Cụm Leiden`, `Thuốc & độc tính` | Tab `Theo UniProt ID` chứa cả 2 form độc lập (dự đoán GO và lân cận PPI), mỗi form có ô `UniProt ID` riêng. Tab `Cụm Leiden` trùng với phần cụm đã hiện trong kết quả `/predict`. | Tách theo việc: `Tra cứu protein` (dự đoán GO + tương tự + cụm), `Phân tích cấu trúc` (upload), `Mạng tương tác` (lân cận PPI), `Thuốc & độc tính` (3 tab con). Bỏ tab `Cụm Leiden` riêng, gom vào `Tra cứu protein`. |
| Tab `Thuốc & độc tính` là một trang dài, 3 form nối nhau bằng `st.divider()` | Cuộn mỏi tay, không thấy ngay có mấy chức năng. | Dùng `st.tabs` lồng: `Độc tính`, `Tương tác thuốc – protein`, `Sàng lọc thuốc`. |
| Mỗi form mặc định `P04637` ở 3 chỗ | Người dùng không biết nên thử gì, dễ bấm nhầm. | Một chỗ chọn mẫu trong sidebar (`P04637`, `A0A024RBG1`, file mẫu); các form dùng lại giá trị mẫu khi ô còn trống. |
| Kết quả trong tab Tra cứu xếp dọc: GO → tương tự → cụm | Cụm Leiden (thông tin ngắn) nằm cuối, khó thấy. | Đưa thẻ tóm tắt lên đầu (gene, cấu hình tin cậy, cụm), rồi mới đến biểu đồ GO, bảng tương tự, chi tiết cụm. |
| Sidebar có mục `Gợi ý demo` ghi đường dẫn `ingestion/data/raw/...` | Thông tin nội bộ, không liên quan người xem demo. | Bỏ đường dẫn file; chỉ giữ danh sách ID mẫu dạng nút chọn nhanh. |

### 3.2 Đồ họa
| Chỗ hiển thị | Hiện tại | Hướng sửa |
| --- | --- | --- |
| Nhãn GO | Bảng 4 cột cho từng namespace MF/BP/CC | Biểu đồ cột ngang top 5 term mỗi namespace (theo score), bảng đầy đủ đặt trong `st.expander` |
| Protein tương tự | Bảng 3 cột | Biểu đồ cột ngang top 5 + bảng trong expander |
| Cụm Leiden | 8 ô `st.metric` | 4 ô chính + biểu đồ tỉ lệ gene bệnh (`st.progress`), cảnh báo bất thường giữ nguyên |
| Độc tính | 3 ô metric | Thêm thanh tiến độ xác suất độc so với ngưỡng (đỏ khi độc, xanh khi không độc) |
| DTI | 3 ô metric | Thêm thanh tiến độ pKd so với ngưỡng 7,0 và nhãn Có/Không |
| Sàng lọc thuốc | Bảng kết quả | Biểu đồ cột ngang ái lực (kcal/mol) xếp theo hạng, bảng chi tiết trong expander |
| Trạng thái API | Caption `Milvus: ok (300 bản ghi)` | Badge gọn: chấm xanh/đỏ + tên dịch vụ, ẩn số liệu kỹ thuật |

### 3.3 Chữ thừa / không liên quan
| Đang có trên UI | Xử lý |
| --- | --- |
| Tiêu đề `Protein3D-PPI-DeepFRI — Demo UI` và caption `Gọi API PPD-20 để dự đoán GO...` | Đổi thành tên sản phẩm ngắn + một câu nói người dùng làm được gì. Bỏ `PPD-20`. |
| `PPD-22 — Độc tính, tương tác thuốc và sàng lọc` | Bỏ `PPD-22`. |
| Caption `Gọi API PPD-22: /predict/toxicity (ESM-2 + MLP), /predict/dti ...` | Bỏ hoàn toàn tên endpoint và tên model. |
| Nhãn `top_k (số GO mỗi namespace và số protein tương tự)` | `Số kết quả mỗi nhóm`, kèm `help` giải thích. |
| `hops`, `limit`, `store=true`, `refresh`, `uniprot_id (bắt buộc khi store=true)` | Nhãn tiếng Việt (`Số bậc`, `Giới hạn`, `Lưu kết quả vào CSDL`, `Chuẩn bị lại cấu trúc thuốc`); giải thích trong `help`. |
| `model_version`, `model: ...`, `stored: ...`, `truncated` | Ẩn khỏi UI (chỉ log/giữ trong API response). |
| `cấu hình D`, `cấu hình B`, `cụm null`, `Dữ liệu demo gồm 100 protein` | Bỏ; thay bằng nhãn dễ hiểu nếu cần (`Đã có cụm` / `Chưa có cụm`). |
| `Bậc (degree)`, `Mật độ`, `Tỉ lệ gene bệnh` | Đổi: `Số kết nối`, `Độ liên kết`, `Tỉ lệ gene bệnh`; giữ thuật ngữ chuẩn, thêm `help`. |
| `Tương tác: Có (active)` / `Không` | `Có tương tác` / `Không có tương tác`. |
| `api PPD-20`, `API PPD-22` trong thông báo lỗi/thành công | Bỏ tên ticket; giữ mã lỗi vì hữu ích khi báo lỗi. |

Quy tắc chung: không hiện mã ticket, tên endpoint, tên model, tham số nội bộ, đường dẫn file trên giao diện. Mã lỗi API (`PROTEIN_NOT_FOUND`, ...) được giữ, đặt sau thông điệp tiếng Việt.

## 4. Thiết kế mới

### 4.1 Cấu trúc trang

```
Sidebar
 ├─ Trạng thái kết nối (chấm + nhãn, nút kiểm tra lại)
 ├─ Máy chủ API (ô nhập, ẩn trong expander "Cài đặt nâng cao")
 └─ Ví dụ nhanh (chọn P04637 / A0A024RBG1 / file mẫu)

Trang chính
├─ Tiêu đề + 1 câu mô tả
└─ Tab chính
   ├─ Tra cứu protein      → 1 ô UniProt ID + Số kết quả → tóm tắt → biểu đồ GO (3 cột MF/BP/CC) → tương tự → cụm thông tin
   ├─ Phân tích cấu trúc    → upload file → tóm tắt + biểu đồ GO + tương tự
   ├─ Mạng tương tác        → UniProt ID + Số bậc + Giới hạn → biểu đồ cột + bảng
   └─ Thuốc & độc tính      → 3 tab con
        ├─ Độc tính protein
        ├─ Tương tác thuốc – protein
        └─ Sàng lọc thuốc
```

- Tab con của `Thuốc & độc tính` mỗi tab chỉ có 1 form và 1 vùng kết quả.
- Kết quả của tab này không làm thay đổi form của tab khác.

### 4.2 Thành phần dùng lại (trong `ui/app.py`)

| Hàm | Vai trò |
| --- | --- |
| `render_bar_chart(labels, values, x_label)` | Vẽ `st.bar_chart` ngang, giới hạn top N, ghi rõ đơn vị |
| `render_score_ratio(label, value, threshold, ok_text, bad_text)` | Thanh tiến độ + nhãn cho độc tính và DTI |
| `render_go_chart(go_predictions)` | 3 cột MF/BP/CC, mỗi cột biểu đồ top 5 + expander bảng đầy đủ |
| `render_api_status(health, error)` | Badge trạng thái gọn ở sidebar |
| `render_examples()` | Danh sách ví dụ chọn nhanh trong sidebar |

### 4.3 Nhãn và câu chữ mới (rút gọn)

| Chỗ | Câu chữ mới |
| --- | --- |
| Tiêu đề | `Protein3D-PPI-DeepFRI` |
| Mô tả | `Dự đoán chức năng protein, tìm protein tương tự, xem mạng tương tác, độc tính và tương tác thuốc.` |
| Tab | `Tra cứu protein`, `Phân tích cấu trúc`, `Mạng tương tác`, `Thuốc & độc tính` |
| Nút | `Dự đoán`, `Phân tích`, `Xem mạng`, `Dự đoán độc tính`, `Dự đoán tương tác`, `Chạy sàng lọc` |
| Thông báo chờ | `Đang dự đoán...`, `Đang phân tích cấu trúc...`, `Đang chạy mô phỏng (có thể mất vài phút)...` — không nêu tên endpoint |
| Lỗi | `Không gọi được máy chủ. Kiểm tra API đang chạy.` / `Lỗi PROTEIN_NOT_FOUND: ...` |
| Gợi ý ID mẫu | `P04637 — TP53 (có cụm)`, `A0A024RBG1 (không có cụm)` |

## 5. Các bước triển khai

### Step 1 — Dọn chữ và hằng số
- [ ] Rà toàn bộ chuỗi trong `ui/app.py`: bỏ mã ticket, tên endpoint, tên model, tham số kỹ thuật, đường dẫn nội bộ.
- [ ] Đổi nhãn, nút, thông báo chờ, thông báo lỗi theo bảng 4.3; thêm `help=` cho tham số kỹ thuật.
- [ ] Bỏ `model_version`, `stored`, `truncated` khỏi phần hiển thị.
- [ ] Giữ mã lỗi API trong thông báo lỗi (đặt sau câu tiếng Việt).

### Step 2 — Sắp xếp lại bố cục
- [ ] Tạo 4 tab mới: `Tra cứu protein`, `Phân tích cấu trúc`, `Mạng tương tác`, `Thuốc & độc tính`.
- [ ] Bỏ tab `Cụm Leiden` riêng; gom thông tin cụm vào kết quả `Tra cứu protein`.
- [ ] Tạo 3 tab con trong `Thuốc & độc tính`.
- [ ] Tạo `render_examples()` trong sidebar; bỏ đường dẫn file nội bộ.
- [ ] Gói ô `API base URL` vào expander `Cài đặt nâng cao`.

### Step 3 — Thêm đồ họa
- [ ] Viết `render_bar_chart`, `render_go_chart`, `render_score_ratio`, `render_api_status`.
- [ ] Áp dụng cho GO, protein tương tự, lân cận PPI, cụm Leiden, độc tính, DTI, sàng lọc thuốc.
- [ ] Bảng chi tiết đặt trong `st.expander` để trang gọn; với namespace không có term thì báo `Không có nhãn`.
- [ ] Kiểm tra màu trạng thái (xanh/đỏ) đọc được và không phụ thuộc riêng màu sắc (có thêm chữ).

### Step 4 — Kiểm thử
- [ ] Cập nhật `processing/tests/test_ui.py` theo nhãn mới; thêm test `AppTest` cho:
  - kết quả độc tính có thanh tiến độ và nhãn `Độc`/`Không độc`;
  - kết quả DTI có nhãn `Có tương tác`/`Không có tương tác`;
  - bảng sàng lọc có biểu đồ và không còn hiện tên endpoint;
  - kết quả `Tra cứu protein` có biểu đồ GO và cụm;
  - không còn chuỗi `PPD-`, `top_k`, `hops`, `model_version` trên giao diện.
- [ ] Chạy `cd processing && ../ingestion/.venv/Scripts/python.exe -m pytest tests/test_ui.py -q -W ignore` — pass toàn bộ.

### Step 5 — Kiểm tra thật và tài liệu
- [ ] Chạy `streamlit.testing.v1.AppTest` với API thật chạy local (uvicorn).
- [ ] Chạy Streamlit local (`127.0.0.1:8501`), mở bằng trình duyệt, xem cả 4 tab và 3 tab con; chụp màn hình để đối chiếu (nếu môi trường cho phép).
- [ ] Cập nhật `ui/README.md` (tên tab mới, số tab) và `docs/ui_demo.md` (kịch bản demo theo bố cục mới).
- [ ] Ghi kết quả vào mục 7 của plan này.

## 6. Kiểm thử và kiểm chứng

- `pytest tests/test_ui.py` pass, không cần mạng.
- Mở UI local: 4 tab hiện đúng thứ tự; mỗi tab chỉ có 1 form chính; kết quả có biểu đồ hoặc thanh tiến độ.
- Không còn chữ thừa: tìm trong `ui/app.py` không thấy `PPD-`, `/predict`, `/drugs`, `model_version`, `top_k` (trừ `help` và tên biến), `hops`, `store=true`, `refresh`, `cấu hình D`, `cụm null`, đường dẫn `ingestion/`.
- API lỗi hoặc tắt: sidebar hiện trạng thái đỏ, các tab không crash; mã lỗi vẫn hiện.
- API và dữ liệu không đổi: test `tests/test_api.py`, `tests/test_therapeutics_api.py` vẫn pass.

## 7. Kết quả triển khai

(điền sau khi làm)

## 8. Định nghĩa hoàn thành (DoD)

- [ ] Bố cục mới theo mục 4.1, không còn tab `Cụm Leiden` riêng và không lặp ô nhập.
- [ ] Có biểu đồ/thanh tiến độ cho GO, protein tương tự, mạng PPI, cụm, độc tính, DTI, sàng lọc.
- [ ] Không còn mã ticket, tên endpoint, tên model, tham số kỹ thuật, đường dẫn nội bộ trên giao diện.
- [ ] Test UI pass; `AppTest` kiểm tra các màn hình chính.
- [ ] Tài liệu `ui/README.md`, `docs/ui_demo.md` khớp giao diện mới.
- [ ] Đã mở UI local để xem; ghi rõ phần chưa kiểm tra được (ví dụ Docker).

## 9. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| `st.bar_chart` không hỗ trợ cột ngang ở bản Streamlit đang dùng | Biểu đồ hiển thị dọc, khó đọc | Chỉ dùng tham số `horizontal=True` sau khi kiểm tra bản cài; nếu không có thì dùng cột dọc với nhãn trục rõ |
| Nhãn mới làm test cũ fail | Test đỏ | Cập nhật test cùng lúc với code, chạy lại toàn bộ `test_ui.py` |
| Ẩn `model_version` làm mất thông tin truy vết | Khó đối chiếu khi demo | Giữ trong response API; ghi chú trong tài liệu |
| Biểu đồ GO có nhiều term trùng tên | Chữ chồng | Chỉ vẽ top 5 mỗi namespace, bảng đầy đủ trong expander |
| Không có JanusGraph khi demo | Tab `Mạng tương tác` báo lỗi | Hiện thông báo rõ ràng, hướng dẫn bật dịch vụ; không crash |

## 10. Câu hỏi mở

- Có cần thêm nút tải kết quả (CSV/JSON) trên UI không?
- Có cần hiển thị cấu trúc 3D (ví dụ NGL viewer) cho protein và thuốc không? (nếu có thì làm ticket riêng vì cần thêm thư viện JS)
- Màu thương hiệu mong muốn (mặc định dùng màu của Streamlit).
