# vector_db (PPD-12)

Lưu embedding DeepFRI vào Milvus Lite và truy vấn láng giềng gần nhất (top-k). Milvus Lite chạy trong tiến trình Python, chỉ là một thư mục file, nên không cần thêm container và không tốn RAM như Milvus standalone.

## Dữ liệu lưu

Mỗi protein có 3 embedding (một cho mỗi model MF, BP, CC) và chúng nằm ở 3 không gian khác nhau. Vì vậy mỗi bản ghi là một cặp `(uniprot_id, namespace)`, khóa chính `id = "<uniprot_id>:<namespace>"`. Có 100 protein → 300 bản ghi.

| Trường | Kiểu | Ghi chú |
| --- | --- | --- |
| `id` | VARCHAR(32), khóa chính | `<uniprot_id>:<MF|BP|CC>` |
| `uniprot_id` | VARCHAR(16) | |
| `namespace` | VARCHAR(4) | `MF` / `BP` / `CC` |
| `embedding` | FLOAT_VECTOR(1536) | đã chuẩn hóa L2 |
| `gene_name` | VARCHAR(64) | từ bảng `proteins` (PPD-6) |
| `structure_source` | VARCHAR(16) | `pdb` / `alphafold` |
| `go_predicted` | VARCHAR(1024) | top-10 GO mỗi namespace, dạng `GO:xxxxxxx:score` nối bằng dấu phẩy |
| `namespace_top` | VARCHAR(16) | namespace của nhãn GO điểm cao nhất |
| `inference_version` | VARCHAR(64) | phiên bản PPD-11 đã sinh embedding |
| `updated_at` | INT64 | Unix timestamp lúc upsert |

Index: HNSW, metric COSINE, `M=16`, `efConstruction=200`, `ef=64`. Tham số nằm trong `config.yaml`.

## Chạy

```bash
cd processing
python -m vector_db upsert      # nạp 300 bản ghi từ output PPD-11
python -m vector_db info
python -m vector_db get --uniprot Q6P444
python -m vector_db search --uniprot Q6P444 --k 10
python -m vector_db search --uniprot Q6P444 --k 10 --namespace BP
python -m vector_db search --vector query.npy --k 10
```

- `upsert` chạy lại an toàn: bản ghi cùng `inference_version` được bỏ qua, bản ghi khác phiên bản được cập nhật.
- `search --uniprot` lấy embedding đã lưu của protein (mặc định namespace MF), trả về chính protein đó ở vị trí đầu. Nếu protein không có bản ghi ở namespace đó thì báo lỗi, không tự chuyển sang namespace khác.
- `k` phải từ 1 đến `max_k` (mặc định 100).
- Vector truyền vào phải đúng 1536 chiều; sai chiều hoặc sai `k` báo lỗi rõ.

## Dùng như thư viện

```python
from vector_db import ProteinVectorStore
from vector_db.schema import CollectionSettings

store = ProteinVectorStore("ingestion/data/processed/vector_db/milvus_lite.db", CollectionSettings())
hits = store.search_by_vector(vector, k=10, namespace="MF")
rows = store.get_by_id("Q6P444")
```

`search_by_vector` trả về danh sách `{uniprot_id, score, gene_name, namespace, structure_source}`. `search_by_uniprot` thêm bước lấy vector của protein. `get_by_id` trả metadata của cả 3 namespace, không trả vector.

## Đầu ra

- `ingestion/data/processed/vector_db/milvus_lite.db/`: thư mục dữ liệu Milvus Lite.

## Giới hạn hiện tại

- Chỉ chạy trên tập demo 100 protein (300 bản ghi).
- Milvus Lite phù hợp cho demo và kiểm thử. Khi lên dữ liệu thật cần đổi sang Milvus server, giữ nguyên schema và hàm truy vấn.
