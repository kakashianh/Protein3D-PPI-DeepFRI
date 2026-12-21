# PPD-22 — Dự đoán độc tính, tương tác thuốc-protein (DTI) và sàng lọc thuốc

**Epic:** Therapeutics mới (mở rộng sau PPD-4) · **Nhãn:** `data`, `model`, `docking`, `serving` · **Trạng thái:** To Do
**Phụ thuộc:** [PPD-6](../PPD-6/plan.md), [PPD-7](../PPD-7/plan.md), [PPD-8](../PPD-8/plan.md), [PPD-11](../PPD-11/plan.md), [PPD-18](../PPD-18/plan.md), [PPD-20](../PPD-20/plan.md)
**Bàn giao:** bổ sung 3 yêu cầu còn thiếu của giảng viên (xem `PROMPT.md`): dự đoán độc tính, dự đoán tương tác thuốc-protein, sàng lọc thuốc.
**Nhánh:** `feat/PPD-22-drug-toxicity` (tạo từ `main` sau khi PR #27 đã merge, `b8e7bbb`)

## 1. Mục tiêu

Bổ sung 3 yêu cầu còn thiếu so với `PROMPT.md`:
- Dự đoán độc tính của protein (toxic / non-toxic).
- Dự đoán tương tác thuốc-protein (DTI) từ cấu trúc protein và thuốc.
- Sàng lọc thuốc (docking + xếp hạng) trên cấu trúc protein.

Nguồn dữ liệu chính người dùng đề xuất: AlphaFold Structure DB (https://alphafold.ebi.ac.uk/download) và STRING DB (https://string-db.org/cgi/download). Plan này đánh giá xem 2 nguồn đó đủ không, và đề xuất nguồn bổ sung khi thiếu.

## 2. Đánh giá nguồn AlphaFold DB + STRING DB

### 2.1 Nguồn chính

| Nguồn | File / URL | Nội dung | Dùng cho |
| --- | --- | --- | --- |
| AlphaFold DB | `UP000005640_9606_HUMAN_v6.tar` (https://ftp.ebi.ac.uk/pub/databases/alphafold/), 23.586 mô hình, 5.177.506.304 bytes (~4,82 GiB) | Cấu trúc dự đoán toàn bộ proteome người (mmCIF + PDB nén gz), có điểm tin cậy pLDDT (B-factor / `_ma_qa_metric_local`) | Cấu trúc receptor cho DTI và docking; trích đặc trưng 3D cho độc tính |
| AlphaFold API | `https://alphafold.ebi.ac.uk/api/prediction/{uniprot}` | URL file mmCIF/PDB/PAE cho từng protein; PAE không có trong tar proteome | Tải lẻ protein ngoài proteome người (độc tính), PAE khi cần |
| STRING DB | `9606.protein.links.v12.5.txt.gz` (59,9 MB), `links.detailed` (98,2 MB), `links.full` (111,4 MB), `physical.links` (7,0 MB), `aliases` (18,9 MB), `info` (1,9 MB), `sequences` (6,4 MB) — https://string-db.org/cgi/download | Mạng PPI người (v12.5 là bản hiện tại; project đang dùng v12.0 trong `ingestion/config.yaml`) | Thêm đặc trưng mạng cho DTI/độc tính; ưu tiên target theo hàng xóm PPI; map gene name |

### 2.2 Nguồn này đủ hay không

| Yêu cầu | AlphaFold DB có gì | STRING DB có gì | Kết luận |
| --- | --- | --- | --- |
| Dự đoán độc tính | Cấu trúc 3D + pLDDT của protein | PPI, gene name | **Không đủ**: thiếu nhãn độc tính (toxic/non-toxic) |
| Dự đoán tương tác thuốc-protein (DTI) | Cấu trúc protein target | PPI protein-protein (không có thuốc) | **Không đủ**: thiếu cặp thuốc-protein và cấu trúc thuốc |
| Sàng lọc thuốc | Cấu trúc receptor (có thể dùng ngay) | Mạng PPI để ưu tiên target | **Thiếu một phần**: thiếu thư viện thuốc 3D và công cụ docking |

Kết luận: AlphaFold DB + STRING DB đủ cho phía **protein** (cấu trúc, mạng PPI, mapping gene/UniProt). Chúng **không có** nhãn độc tính, không có dữ liệu thuốc, không có công cụ docking. Vì vậy cần bổ sung nguồn như mục 3. STITCH (tương tác hóa chất-protein của nhóm STRING) đã ngừng cập nhật từ 2016 (v5.0), không nên dùng làm nguồn chính.

### 2.3 Tài nguyên máy

- Máy: khoảng 4 GB RAM, 61 GB đĩa trống tại `D:` (kiểm tra ngày 21/12/2026).
- `UP000005640_9606_HUMAN_v6.tar` nặng 4,82 GiB nén; giải nén toàn bộ sẽ tốn thêm hàng chục GB. **Không giải nén toàn bộ**: hoặc gọi AlphaFold API theo danh sách UniProt ID cần, hoặc đọc stream tar và chỉ trích các accession cần (100 protein demo, nhóm drug target, nhóm protein độc).
- STRING `9606.protein.links.v12.5.txt.gz` (59,9 MB) tải và xử lý được trong RAM 4 GB.
## 3. Nguồn dữ liệu đề xuất bổ sung

| Nhu cầu | Nguồn đề xuất | Nội dung / kích thước | Ghi chú |
| --- | --- | --- | --- |
| Nhãn độc tính protein | UniProtKB/Swiss-Prot keyword `KW-0800` (Toxin, reviewed) làm nhãn dương; negative từ reviewed không có `KW-0800`/`KW-0020` (allergen) | Tox-Prot khoảng 7.000 protein toxin đã review; UniProt crawler của PPD-6 đã có sẵn, chỉ cần thêm truy vấn keyword | Độc tính ở người rất ít (hầu hết toxin là của động vật/vi khuẩn) → module độc tính dùng protein nhiều loài, tải cấu trúc qua AlphaFold API |
| Nhãn độc tính tham chiếu | Bộ benchmark ToxDL / ToxDL2 / ToxinPred2 (FASTA, nhãn 0/1) | ToxinPred2: 8.233 dương / 8.233 âm; ToxDL2: 4.900 dương / 9.800 âm | Dùng để so sánh, nếu cần bộ chia train/val/test chuẩn |
| Nhãn DTI | Davis (68 thuốc × 379 kinase, ~25.772 cặp, pKd), KIBA (~117.657 cặp, 2.068 thuốc × 229 target) | Bộ benchmark DTI nhỏ, tải qua Zenodo/TDC (`tdc.multi_pred.DTI`) | Phù hợp demo trên RAM 4 GB; có sẵn split chuẩn |
| Nhãn DTI mở rộng | BindingDB (`BindingDB_All` TSV, lọc subset người; SDF 2D ~1,49 GB) hoặc ChEMBL | Nhiều cặp thuốc-protein hơn, có IC50/Ki/Kd và SMILES | Chỉ lọc subset để tránh quá tải; ghi rõ giấy phép |
| Cấu trúc thuốc / SMILES | PubChem (PUG-REST, SDF), ChEMBL; DrugBank cần đăng ký tài khoản | SMILES + 3D conformer | Davis/KIBA đã có sẵn SMILES, chỉ cần RDKit tạo 3D |
| Sàng lọc thuốc — thư viện ligand | DrugBank approved (khoảng vài nghìn thuốc) hoặc ZINC "drug-like" subset, PubChem | Bắt đầu nhỏ: 50–100 thuốc approved có SMILES cho demo | Tăng dần sau khi pipeline chạy ổn |
| Sàng lọc thuốc — docking | AutoDock Vina 1.2.7 (binary Windows/Linux; wheel pip `vina` chỉ có Linux x86_64), Meeko 0.8.0 (PDBQT), RDKit | Rigid docking, khoảng vài giây đến vài chục giây mỗi ligand trên CPU | Chạy trong Docker Linux để tránh lỗi wheel trên Windows |
| Sàng lọc thuốc — tìm túi gắn | fpocket (https://github.com/Discngine/fpocket) hoặc P2Rank | Phát hiện túi trên cấu trúc AlphaFold | Người dùng có thể chỉ định vị trí active site nếu UniProt có |

## 4. Liên kết với ticket khác

| Ticket | Quan hệ | Nội dung bàn giao |
| --- | --- | --- |
| [PPD-6](../PPD-6/plan.md) | Đi trước | Crawler UniProt/STRING; tái dùng cách tải và map gene |
| [PPD-7](../PPD-7/plan.md), [PPD-8](../PPD-8/plan.md) | Đi trước | Parser mmCIF/PDB, contact map Cα |
| [PPD-11](../PPD-11/plan.md), [PPD-13](../PPD-13/plan.md) | Đi trước | Embedding DeepFRI/ESM-2 cho protein feature |
| [PPD-18](../PPD-18/plan.md) | Đi trước | Module metric Fmax/AUPR/Smin để đánh giá |
| [PPD-19](../PPD-19/plan.md) | Đi trước | Pipeline ESM-2/node2vec, cách chia seed và so sánh model |
| [PPD-20](../PPD-20/plan.md) | Đi trước | API FastAPI; thêm endpoint mới |
| [PPD-21](../PPD-21/plan.md) | Đi trước | UI Streamlit; thêm tab mới |

## 5. Thiết kế

### 5.1 Kiến trúc

```
AlphaFold API/DB + STRING + nguồn bổ sung (UniProt, Davis/KIBA, PubChem/DrugBank)
        ↓ (script tải, không commit dữ liệu)
ingestion/data/external/  (cấu trúc, nhãn, SMILES, thư viện thuốc)
        ↓
therapeutics/{toxicity,dti,screening}  → models/therapeutics/, results/therapeutics/
        ↓
API (api/) + UI (ui/) — endpoint/tab mới
```

### 5.2 Thành phần dự kiến

| Thư mục / file | Nội dung |
| --- | --- |
| `therapeutics/common/` | Tải dữ liệu (AlphaFold API, STRING links, UniProt, Davis/KIBA, PubChem), map UniProt ↔ STRING ↔ gene, chia split, cache |
| `therapeutics/toxicity/` | Nhãn UniProt KW-0800, đặc trưng protein (ESM-2/DeepFRI), model phân loại, đánh giá |
| `therapeutics/dti/` | Cặp thuốc-protein (Davis/KIBA, BindingDB subset), đặc trưng thuốc (Morgan fingerprint RDKit), model, đánh giá |
| `therapeutics/screening/` | Chọn receptor AlphaFold, tìm túi (fpocket/P2Rank), chuyển ligand sang PDBQT (Meeko), chạy Vina, xếp hạng, kiểm chứng redock |
| `therapeutics/config.yaml`, `README.md` | Cấu hình đường dẫn, ngưỡng, cách chạy |
| `processing/tests/test_therapeutics.py` | Test không cần tải mạng: đọc dữ liệu mẫu, chia split, metric, xếp hạng kết quả docking |

### 5.3 Phần A — Dự đoán độc tính protein

- Dữ liệu: dương = UniProt reviewed `KW-0800` (Toxin); âm = UniProt reviewed không có `KW-0800`, `KW-0020` (allergen); loại chuỗi < 35 aa và ký tự lạ (theo cách ToxinPred2/ToxDL). Tải nhãn + FASTA; cấu trúc lấy từ AlphaFold API theo accession (chỉ các protein cần).
- Chia split: theo cụm tương đồng (ví dụ CD-HIT 40% nếu cài được) hoặc ít nhất theo protein, không trùng giữa train/val/test; ghi lại tỷ lệ dương/âm.
- Đặc trưng: so sánh (1) ESM-2 embedding (tái dùng pipeline PPD-19) và (2) đặc trưng cấu trúc (contact map/DeepFRI từ cấu trúc AlphaFold). Với protein dài, cắt đoạn như PPD-19.
- Model: baseline logistic regression + MLP 2 lớp; early stopping theo val AUPR; 3 seed.
- Đánh giá: AUPR, ROC-AUC, Fmax (module PPD-18), so với đoán ngẫu nhiên.
- Đầu ra: `models/therapeutics/toxicity/` (checkpoint, metrics), `results/therapeutics/toxicity.csv`.
- API dự kiến: `POST /predict/toxicity` nhận `uniprot_id` (và/hoặc upload cấu trúc) → `score`, `is_toxic`, `threshold`.
### 5.4 Phần B — Dự đoán tương tác thuốc-protein (DTI)

- Dữ liệu: Davis (pKd) và KIBA làm benchmark chính; BindingDB subset người (lọc target có trong dữ liệu demo hoặc có cấu trúc AlphaFold) để mở rộng.
- Đặc trưng protein: embedding ESM-2/DeepFRI đã có, thêm đặc trưng mạng STRING (hàng xóm PPI hoặc embedding node2vec từ PPD-19).
- Đặc trưng thuốc: Morgan fingerprint (RDKit, 1024/2048 bit) hoặc descriptor đơn giản; tạo 3D từ SMILES khi cần.
- Model: hai nhánh (protein MLP + thuốc MLP/GIN) rồi ghép để dự đoán affinity (hồi quy) và/hoặc phân loại tương tác với ngưỡng (ví dụ pKd >= 7 với Davis, KIBA >= 12.1 như các bài DTI). Chia split kiểu cold-drug/cold-protein để tránh rò rỉ; báo cáo cả split ngẫu nhiên.
- Đánh giá: AUPR/AUROC (phân loại), RMSE/CI (hồi quy), so với baseline (chỉ protein, chỉ thuốc, ngẫu nhiên).
- Đầu ra: `models/therapeutics/dti/`, `results/therapeutics/dti.csv`.
- API dự kiến: `POST /predict/dti` nhận `uniprot_id` + `smiles` (hoặc `drug_name`/CID) → `score`, `affinity`, `threshold`.

### 5.5 Phần C — Sàng lọc thuốc (docking)

- Receptor: cấu trúc AlphaFold của target (ví dụ protein trong 100 demo có pLDDT cao; ưu tiên target có thuốc đã biết để kiểm chứng). Kiểm tra cấu trúc không có ligand/water; cắt vùng rối pLDDT thấp nếu cần.
- Túi gắn: fpocket hoặc P2Rank để tìm túi, hoặc lấy vị trí active site từ UniProt nếu có annotation.
- Thư viện: 50–100 thuốc approved (SMILES từ PubChem/DrugBank/ChEMBL) → RDKit thêm H, tạo 3D → Meeko tạo PDBQT. Receptor: Meeko chuẩn bị PDBQT (hoặc dùng công cụ có sẵn trong Docker Linux).
- Docking: AutoDock Vina 1.2.7, box bao túi, `exhaustiveness=8`, `cpu` giới hạn (máy 4 core); chạy trong Docker Linux để dùng wheel/binary ổn định.
- Kết quả: bảng `drug_name`, `affinity_kcal_mol`, `rank`, `pose_file`.
- Kiểm chứng: redock thuốc đã biết của target (nếu có) và so RMSD pose với vị trí tham chiếu (< 2 Å) nếu có cấu trúc phức hợp; nếu không có thì so thứ hạng các thuốc đã biết tác động target. Ghi rõ hạn chế: cấu trúc AlphaFold là mô hình dự đoán, không có ligand/cofactor, vùng rối kém tin cậy, docking là xấp xỉ.
- Đầu ra: `results/therapeutics/screening/<uniprot_id>.csv` + `docs/therapeutics.md`.
- API dự kiến: `POST /drugs/screen` (chạy giới hạn 50–100 ligand, có thể chạy nền), UI tab mới hiển thị bảng xếp hạng.

### 5.6 Giới hạn cần ghi rõ trong tài liệu

- Dữ liệu demo hiện tại là 100 protein; 3 phần mới cần thêm dữ liệu ngoài (không chỉ 100 protein) và cấu trúc AlphaFold cho protein ngoài proteome người (độc tính) tải qua API.
- Độc tính: nhãn từ UniProt keyword là nhãn chức năng đã chú thích, không phải độc tính đo thực nghiệm theo liều; độc tính thuốc nhỏ (hERG, Ames, Tox21) **ngoài phạm vi** plan này.
- DTI: dữ liệu chủ yếu kinase inhibitor (Davis/KIBA), không đại diện mọi họ protein.
- Docking: không thay thế thí nghiệm; điểm Vina chỉ là xếp hạng tương đối.

## 6. Các bước triển khai

### Step 1 — Khảo sát và tải dữ liệu
- [ ] Viết `therapeutics/common/download.py`: tải STRING links/aliases (v12.5 hoặc giữ v12.0 cho khớp dữ liệu cũ), AlphaFold API theo danh sách accession, UniProt toxin, Davis/KIBA.
- [ ] Lưu dữ liệu vào `ingestion/data/external/` (thêm vào `.gitignore`), ghi `manifest.json` (URL, ngày tải, số bản ghi, kích thước).
- [ ] Map UniProt ID ↔ STRING ID ↔ gene name bằng `aliases` + `info`; kiểm tra tỷ lệ map được trên 100 protein demo.
- [ ] Không giải nén toàn bộ tar proteome người; ghi rõ cách trích chọn nếu dùng tar.

### Step 2 — Module độc tính
- [ ] Tải nhãn toxin (`KW-0800`) và negative từ UniProt; lọc chuỗi ngắn/ký tự lạ; chia split theo cụm.
- [ ] Tính đặc trưng ESM-2 (và/hoặc DeepFRI) cho tập train/val/test; lưu cache.
- [ ] Train baseline + MLP 3 seed; chọn model theo val AUPR.
- [ ] Đánh giá bằng module PPD-18, ghi `results/therapeutics/toxicity.csv`.

### Step 3 — Module DTI
- [ ] Tải Davis/KIBA (và BindingDB subset nếu đủ chỗ); chuẩn hóa cặp `(uniprot_id, smiles, affinity)`.
- [ ] Tính Morgan fingerprint (RDKit), ghép với embedding protein (và đặc trưng STRING nếu có).
- [ ] Chia split cold-drug/cold-protein; train model 3 seed; chọn theo val AUPR.
- [ ] Đánh giá AUPR/AUROC/RMSE + baseline; ghi `results/therapeutics/dti.csv`.

### Step 4 — Module sàng lọc thuốc
- [ ] Chọn 1–2 target demo có cấu trúc AlphaFold; tìm túi bằng fpocket/P2Rank; kiểm tra pLDDT vùng túi.
- [ ] Chuẩn bị receptor và ligand PDBQT (Meeko/RDKit) cho 50–100 thuốc; viết script chạy Vina.
- [ ] Chạy docking, xếp hạng, lưu CSV; kiểm chứng redock (nếu có) và ghi hạn chế.
- [ ] Docker profile mới (hoặc thêm vào Dockerfile hiện có) cho Vina/fpocket; thêm mục trong `docs/`.

### Step 5 — Tích hợp API và UI
- [ ] Thêm endpoint `/predict/toxicity`, `/predict/dti`, `/drugs/screen` vào `api/` (có kiểm tra đầu vào, mã lỗi như PPD-20).
- [ ] Thêm tab mới trong `ui/app.py` gọi các endpoint; hiển thị bảng kết quả và lỗi.
- [ ] Tách PR riêng nếu plan quá lớn; không đổi endpoint cũ.

### Step 6 — Kiểm thử, tài liệu
- [ ] Test `processing/tests/test_therapeutics.py`: đọc dữ liệu mẫu, chia split, kiểm tra metric, xếp hạng, map ID; không cần mạng.
- [ ] Viết `docs/therapeutics.md`: nguồn, cách chạy, kết quả, giới hạn, giấy phép dữ liệu.
- [ ] Cập nhật `.task/PPD-22/plan.md` mục kết quả; cập nhật `PROMPT.md`/báo cáo nếu cần.

## 7. Kiểm thử và kiểm chứng

- Chạy thử từng phần trên tập nhỏ trước (ví dụ 500–2.000 protein độc tính, Davis đầy đủ, 20–50 thuốc docking), ghi thời gian và RAM.
- Metric chính: AUPR/ROC-AUC/Fmax cho độc tính và DTI; Vina affinity + redock RMSD cho sàng lọc.
- Không rò rỉ dữ liệu: split ghi rõ theo protein/thuốc; test chứng minh thay nhãn test không đổi quá trình chọn model.
- Ghi lại toàn bộ thời gian chạy và kích thước dữ liệu tải vào mục kết quả.

## 8. Định nghĩa hoàn thành (DoD)

- [ ] Có module độc tính: train được, có metric trên val/test, có predictions.
- [ ] Có module DTI: train được trên Davis/KIBA (và/hoặc BindingDB), có metric so với baseline.
- [ ] Có pipeline sàng lọc thuốc: docking ít nhất 1 target × 50 thuốc, có bảng xếp hạng + kiểm chứng (nếu có dữ liệu tham chiếu).
- [ ] Nguồn dữ liệu được ghi rõ trong docs (AlphaFold + STRING + nguồn bổ sung, URL, kích thước, giấy phép).
- [ ] Test tự động pass không cần mạng/TensorFlow; tài liệu và plan cập nhật.
- [ ] API/UI (nếu làm ở PPD-22) có test và không làm hỏng endpoint/tab cũ.

## 9. Rủi ro và cách giảm thiểu

| Rủi ro | Ảnh hưởng | Giảm thiểu |
| --- | --- | --- |
| AlphaFold + STRING thiếu nhãn thuốc/độc tính | Không train được model | Dùng nguồn bổ sung ở mục 3; ghi rõ trong plan/báo cáo |
| Proteome người AlphaFold 4,82 GiB, máy 4 GB RAM | Hết đĩa/RAM khi giải nén | Tải lẻ theo accession qua AlphaFold API; chỉ stream tar khi thật cần |
| Docking chậm trên CPU | Lâu, khó demo | Giới hạn 50–100 ligand, 1–2 target, exhaustiveness 8, chạy nền |
| Vina pip wheel chỉ Linux x86_64 | Lỗi cài trên Windows | Chạy trong Docker Linux (profile riêng) |
| Dữ liệu độc tính lệch loài (người ít toxin) | Model không dùng được cho người | Ghi rõ phạm vi nhiều loài; báo cáo điểm theo từng loài |
| DTI chủ yếu kinase | Kết quả không tổng quát | Ghi rõ giới hạn; thử thêm BindingDB subset |
| Giấy phép dữ liệu (DrugBank, ChEMBL, BindingDB) | Không được phân phối lại | Chỉ tải khi chạy, không commit dữ liệu; ghi nguồn và giấy phép |
| Rò rỉ train/test | Metric ảo | Split cold-drug/cold-protein; test kiểm tra rò rỉ |
| Cấu trúc AlphaFold không có ligand/pocket | Docking kém chính xác | Dùng pLDDT lọc vùng, fpocket/P2Rank, nêu rõ hạn chế |

## 10. Câu hỏi mở

- Có bắt buộc chỉ dùng dữ liệu người không? Nếu có, module độc tính sẽ phải dùng GO/nhãn khác vì người rất ít protein toxin.
- Có cần dự đoán độc tính thuốc nhỏ (Tox21/hERG/Ames) không, hay chỉ độc tính protein?
- DTI làm bài toán phân loại (có/không tương tác) hay hồi quy ái lực, hay cả hai?
- Thư viện sàng lọc thuốc dùng bộ nào: DrugBank approved, ZINC, hay danh sách 50–100 thuốc tự chọn?
- Có tích hợp API/UI ngay trong PPD-22 hay tách ticket sau?
- Có ưu tiên phần nào trước (độc tính / DTI / docking) để làm demo trước không?
