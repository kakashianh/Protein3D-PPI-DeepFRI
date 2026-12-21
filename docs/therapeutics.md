# PPD-22 — Therapeutics: độc tính, DTI và sàng lọc thuốc

Tài liệu cho 3 yêu cầu bổ sung của đồ án (xem `PROMPT.md`). Code ở `therapeutics/`,
test ở `processing/tests/test_therapeutics.py`, kết quả ở `results/therapeutics/`.

## 1. Nguồn dữ liệu đã dùng

| Nguồn | Dữ liệu tải | Kích thước | Dùng cho |
| --- | --- | --- | --- |
| UniProt REST (`reviewed:true AND keyword:KW-0800`, phủ định `KW-0800`/`KW-0020`) | 300 protein toxin + 300 protein không độc, lọc chuỗi 35–600 aa | < 1 MB | Nhãn độc tính |
| GraphDTA Davis (`data/davis/{Y,ligands_can.txt,proteins.txt}`) | 68 thuốc × 442 target, chọn 120 target → 8.160 cặp | ~0,6 MB | Nhãn DTI (Kd → pKd) |
| AlphaFold DB API (`/api/prediction/P00533`) | Cấu trúc monomer EGFR v6 (AF-P00533-F1), pLDDT trung bình 75,94 | 0,77 MB | Receptor cho docking |
| PubChem PUG-REST | SMILES của 12 thuốc | < 5 KB | Ligand cho docking |
| AutoDock Vina 1.2.7 | `vina_1.2.7_win.exe` | 1,23 MB | Docking |

Tổng dữ liệu tải về `ingestion/data/external/` là **4,4 MB** (không giải nén tar proteome người 4,82 GiB của AlphaFold; không tải toàn bộ STRING). ESM-2 8M dùng cache sẵn có `~/.cache/huggingface` (30 MB).

AlphaFold DB và STRING DB chỉ cung cấp cấu trúc protein và mạng PPI, không có nhãn độc tính hay dữ liệu thuốc, nên plan PPD-22 đã đề xuất và dùng thêm các nguồn trên.

## 2. Cài đặt và chạy

```bash
ingestion/.venv/Scripts/python.exe -m pip install --no-cache-dir rdkit openbabel-wheel
ingestion/.venv/Scripts/python.exe -m therapeutics toxicity
ingestion/.venv/Scripts/python.exe -m therapeutics dti
ingestion/.venv/Scripts/python.exe -m therapeutics screening
```

- `--force`: tải lại dữ liệu, tính lại embedding.
- `screening --limit N`, `screening --target <UniProt>`: giới hạn số thuốc hoặc đổi target.
- Lưu ý Windows: dùng `obabel.exe` trong venv; code tự tìm qua `find_obabel()`.

## 3. Kết quả dự đoán độc tính

Dữ liệu: 291 dương (toxin) + 300 âm = 591 protein; chia stratified seed 0: train 413 / val 89 / test 89. Đặc trưng: ESM-2 8M mean-pool, 320 chiều. Chọn epoch/seed chỉ theo val AUPR. Tổng thời gian chạy (gồm tải nhãn + tính ESM-2 + train): 276,21 giây.

| Model | Seed | Split | AUPR | ROC-AUC | Fmax | F1 (ngưỡng 0,5) |
| --- | --- | --- | --- | --- | --- | --- |
| logistic regression | – | val | 0,9899 | 0,9894 | 0,9425 | 0,9333 |
| logistic regression | – | test | 0,9778 | 0,9717 | 0,9556 | 0,9451 |
| MLP | 0 | val | 0,9937 | 0,9939 | 0,9663 | 0,9451 |
| MLP | 0 | test | 0,9670 | 0,9626 | 0,9451 | 0,9213 |
| MLP | 1 | val | 0,9921 | 0,9914 | 0,9663 | 0,9663 |
| MLP | 1 | test | 0,9768 | 0,9702 | 0,9451 | 0,9451 |
| MLP | 2 | val | 0,9908 | 0,9904 | 0,9545 | 0,9535 |
| MLP | 2 | test | 0,9788 | 0,9732 | 0,9556 | 0,9556 |

- Model lưu ở `models/therapeutics/toxicity/checkpoint.pt` (seed tốt nhất theo val: seed 0), metrics ở `models/therapeutics/toxicity/metrics.json`.
- File kết quả: `results/therapeutics/toxicity_metrics.csv`, `results/therapeutics/toxicity.md`.

## 4. Kết quả dự đoán tương tác thuốc-protein (DTI)

Dữ liệu Davis: Kd (nM) đổi thành pKd = 9 − log10(Kd); nhãn dương khi pKd ≥ 7,0 (Kd ≤ 100 nM, 18,93 % cặp). Chọn 120 target có nhiều cặp dương nhất → 8.160 cặp (68 thuốc). Chia cold-target seed 0: train 5.712 / val 1.224 / test 1.224 (target val/test không có trong train). Đặc trưng: ESM-2 320 chiều cho protein + Morgan fingerprint 1024 bit (radius 2) cho thuốc. Tổng thời gian: 218,84 giây.

| Model | Seed | Split | AUPR | ROC-AUC | F1 (pKd ≥ 7) | RMSE | Pearson |
| --- | --- | --- | --- | --- | --- | --- | --- |
| trung bình train (5,8646) | – | val | 0,1691 | 0,5000 | 0,0000 | 1,0500 | – |
| trung bình train | – | test | 0,2002 | 0,5000 | 0,0000 | 1,1136 | – |
| DTI MLP | 0 | val | 0,5500 | 0,8684 | 0,2344 | 0,8339 | 0,5811 |
| DTI MLP | 0 | test | 0,5259 | 0,8254 | 0,2185 | 0,9245 | 0,5447 |
| DTI MLP | 1 | val | 0,5574 | 0,8623 | 0,2879 | 0,8401 | 0,5748 |
| DTI MLP | 1 | test | 0,5284 | 0,8225 | 0,2007 | 0,9286 | 0,5368 |
| DTI MLP | 2 | val | 0,5631 | 0,8674 | 0,2891 | 0,8418 | 0,5778 |
| DTI MLP | 2 | test | 0,5265 | 0,8240 | 0,2253 | 0,9339 | 0,5348 |

- Chọn seed theo val RMSE (thấp nhất): seed 0 (val RMSE 0,8339). Model ở `models/therapeutics/dti/checkpoint.pt`; file kết quả `results/therapeutics/dti_metrics.csv`, `results/therapeutics/dti.md`.
- So với baseline trung bình train: AUPR test 0,526 so với 0,200; ROC-AUC 0,825 so với 0,500.

## 5. Kết quả sàng lọc thuốc (docking)

- Receptor: EGFR (P00533), cấu trúc AlphaFold v6 (AF-P00533-F1, pLDDT trung bình 75,94), 11.074 nguyên tử trong PDBQT (9.392 nguyên tử nặng + 1.682 hydrogen phân cực thêm bằng Open Babel `-xr -p 7.4`).
- Vị trí túi: tâm hộp = trung bình tọa độ nguyên tử nặng của residue 790–796 (vùng hinge, có Met793): (-15,994; 32,562; 16,742). Hộp 22 × 22 × 22 Å.
- Docking: AutoDock Vina 1.2.7, `exhaustiveness=8`, `cpu=4`, seed 42; ligand tạo 3D bằng RDKit (ETKDGv3 + MMFF), chuyển PDBQT bằng Open Babel (điện tích Gasteiger).
- Thư viện demo: 6 thuốc ức chế EGFR đã biết + 6 thuốc không nhắm EGFR (decoy). Tổng thời gian: 660,06 giây (~55 giây/ligand), 0 ligand lỗi.

| Hạng | Thuốc | Ái lực (kcal/mol) | Nhóm |
| --- | --- | --- | --- |
| 1 | dacomitinib | -6,491 | EGFR |
| 2 | osimertinib | -6,406 | EGFR |
| 3 | amoxicillin | -6,295 | decoy |
| 4 | lapatinib | -6,099 | EGFR |
| 5 | gefitinib | -5,992 | EGFR |
| 6 | ibuprofen | -5,990 | decoy |
| 7 | afatinib | -5,942 | EGFR |
| 8 | aspirin | -5,777 | decoy |
| 9 | acetaminophen | -5,552 | decoy |
| 10 | erlotinib | -5,333 | EGFR |
| 11 | caffeine | -5,185 | decoy |
| 12 | metformin | -4,885 | decoy |

- File kết quả: `results/therapeutics/screening_P00533.csv`, `results/therapeutics/screening_P00533_meta.json`. Pose ở `ingestion/data/external/screening/poses/` (không commit).
- Nhận xét: 4/6 thuốc EGFR vào top 5 (dacomitinib hạng 1, osimertinib hạng 2, lapatinib hạng 4, gefitinib hạng 5), nhưng decoy amoxicillin vẫn hạng 3 và ibuprofen hạng 6 → điểm Vina một mình chưa đủ tách chọn lọc. So với lần chạy trước (receptor không có hydrogen phân cực): decoy không tụt đều — ibuprofen 4→6, amoxicillin 3→3, aspirin 9→8 (tăng hạng), acetaminophen 8→9, caffeine 11→11, metformin 12→12; thứ hạng thuốc EGFR đổi (dacomitinib 2→1, osimertinib 7→2, lapatinib 6→4, gefitinib 1→5), không cải thiện rõ khả năng phân biệt. Chưa có redocking RMSD để kiểm chứng pose vì không có cấu trúc phức hợp tham chiếu trong quy trình này.

## 6. Giới hạn

- **Độc tính**: nhãn là chú thích UniProt theo keyword (không phải độc tính đo theo liều); phần lớn toxin ngoài người (vi khuẩn/động vật) nên mô hình có thể học khác biệt loài; 300 protein âm lấy đầu danh sách từ một số sinh vật mẫu, không phải mẫu ngẫu nhiên toàn Swiss-Prot. Chưa làm độc tính thuốc nhỏ (hERG/Ames/Tox21).
- **DTI**: Davis chỉ có kinase inhibitor (68 thuốc); chưa thử BindingDB; chia cold-target nên kết quả thấp hơn chia ngẫu nhiên; điểm F1 ở ngưỡng pKd ≥ 7 còn thấp (0,20–0,23).
- **Sàng lọc**: cấu trúc AlphaFold là mô hình dự đoán, không có ligand/cofactor; hộp docking lấy thủ công từ residue 790–796; chưa redock kiểm chứng; điểm Vina chỉ xếp hạng tương đối, không thay thế thí nghiệm. Máy 4 core nên mỗi ligand mất ~1 phút.
- **Tích hợp API/UI** (Step 5 của plan): chưa làm trong đợt này; có thể tách ticket sau với endpoint `/predict/toxicity`, `/predict/dti`, `/drugs/screen` và tab UI mới. Model và hàm dự đoán đã sẵn sàng (`load_checkpoint`, `predict_toxicity`, `predict_pkd`).
