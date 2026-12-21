# PPD-22 — Therapeutics: độc tính, DTI và sàng lọc thuốc

Package `therapeutics/` bổ sung 3 yêu cầu còn thiếu so với `PROMPT.md`:
- `toxicity.py` — dự đoán độc tính protein (UniProt `KW-0800` + ESM-2 + MLP).
- `dti.py` — dự đoán tương tác thuốc-protein (Davis: ESM-2 + Morgan fingerprint + MLP).
- `screening.py` — sàng lọc thuốc bằng docking (AlphaFold DB + AutoDock Vina).

## Dữ liệu và nguồn

| Nguồn | Dùng cho | Ghi chú |
| --- | --- | --- |
| AlphaFold DB (`https://alphafold.ebi.ac.uk/api/prediction/{uniprot}`) | Cấu trúc receptor cho docking | Tải lẻ theo UniProt ID, không tải toàn bộ proteome (tiết kiệm đĩa) |
| STRING DB (`https://string-db.org/cgi/download`) | Ngữ cảnh PPI (tham chiếu) | Không có nhãn thuốc/độc tính |
| UniProt (`reviewed:true AND keyword:KW-0800`, phủ định `KW-0800`/`KW-0020`) | Nhãn độc tính protein | Tải 300 dương + 300 âm |
| GraphDTA Davis (`https://raw.githubusercontent.com/thinng/GraphDTA/master/data/davis`) | Cặp thuốc-protein (Kd → pKd) | 68 thuốc × 442 target, chọn 120 target nhiều active nhất |
| PubChem PUG-REST | SMILES thuốc cho docking | Cache ở `ingestion/data/external/screening/drug_smiles.json` |
| AutoDock Vina 1.2.7 | Docking | Tải binary vào `therapeutics/bin/` (bị gitignore) |

Dữ liệu tải về nằm trong `ingestion/data/external/` (không commit). Model ở
`models/therapeutics/` (không commit). Kết quả tóm tắt ở `results/therapeutics/`.

## Cài đặt

```bash
# trong venv sẵn có
ingestion/.venv/Scripts/python.exe -m pip install --no-cache-dir rdkit openbabel-wheel
```

- `rdkit`: Morgan fingerprint (DTI) và tạo 3D cho ligand (screening).
- `openbabel-wheel`: chuyển PDB → PDBQT (`obabel`), cần cho screening.
- Vina: tự tải khi chạy `screening` (Windows: `vina_1.2.7_win.exe`, Linux: `vina_1.2.7_linux_x86_64`).

## Chạy

Chạy từ thư mục gốc repo:

```bash
ingestion/.venv/Scripts/python.exe -m therapeutics toxicity
ingestion/.venv/Scripts/python.exe -m therapeutics dti
ingestion/.venv/Scripts/python.exe -m therapeutics screening
# hoặc
ingestion/.venv/Scripts/python.exe -m therapeutics all --skip-screening
```

- `--force`: tải lại dữ liệu và tính lại embedding.
- `screening --limit N`: chỉ dùng N thuốc đầu; `--target P00533`: đổi target.
- Lần chạy đầu cần tải ESM-2 (đã có cache `~/.cache/huggingface`), dữ liệu và Vina.

## Kết quả (demo, seed 0–2)

Xem `results/therapeutics/toxicity.md`, `dti.md`, `screening_<UniProt>.csv`, `screening_<UniProt>_meta.json` và `docs/therapeutics.md`.

## Giới hạn

- Nhãn độc tính là chú thích UniProt theo từ khóa, không phải độc tính đo theo liều; phần lớn toxin ngoài người nên có thể lệch loài. Dữ liệu âm lấy từ một số sinh vật mẫu.
- Davis chỉ gồm kinase inhibitor; split cold-target (target val/test không có trong train).
- Cấu trúc AlphaFold là mô hình dự đoán, không có ligand/cofactor; điểm Vina chỉ để xếp hạng tương đối, không thay thế thí nghiệm.
- Máy 4 GB RAM / 4 core: Vina cần khoảng 1–2 phút mỗi ligand với box 22 Å, exhaustiveness 8; thư viện demo để 12 thuốc.
