"""PPD-21 Streamlit demo UI for the PPD-20 API."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import streamlit as st

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from ui.api_client import (  # noqa: E402
    ApiClient,
    ApiClientError,
    MAX_UPLOAD_BYTES,
    THERAPEUTICS_DRUGS,
    validate_sequence,
    validate_smiles_input,
    validate_structure_upload,
    validate_uniprot_id,
)

NAMESPACES = ("MF", "BP", "CC")
DEFAULT_BASE_URL = os.environ.get("API_BASE_URL", "http://127.0.0.1:8000")

st.set_page_config(
    page_title="Protein3D-PPI-DeepFRI Demo",
    page_icon="🧬",
    layout="wide",
)


@st.cache_data(ttl=10, show_spinner=False)
def fetch_health(base_url: str) -> tuple[dict | None, dict | None]:
    """Return (health body, error info); errors are data so the UI stays up."""

    try:
        return ApiClient(base_url).health(), None
    except ApiClientError as exc:
        return None, {"code": exc.code, "message": exc.message}


def show_api_error(exc: ApiClientError) -> None:
    st.error(str(exc))


def render_go(go_predictions: list[dict]) -> None:
    if not go_predictions:
        st.info("Không có nhãn GO dự đoán.")
        return
    by_namespace: dict[str, list[dict]] = {name: [] for name in NAMESPACES}
    for item in go_predictions:
        namespace = str(item.get("namespace") or "Khác").upper()
        by_namespace.setdefault(namespace, []).append(item)
    for namespace, items in by_namespace.items():
        if not items:
            continue
        rows = sorted(items, key=lambda row: float(row.get("score", 0.0)), reverse=True)
        st.markdown(f"**{namespace}** — {len(rows)} term")
        st.dataframe(
            [
                {
                    "GO ID": row.get("go_id", ""),
                    "Tên": row.get("name", ""),
                    "Namespace": row.get("namespace", ""),
                    "Score": round(float(row.get("score", 0.0)), 4),
                }
                for row in rows
            ],
            hide_index=True,
        )


def render_similar(rows: list[dict]) -> None:
    if not rows:
        st.info("Không có protein tương tự.")
        return
    st.dataframe(
        [
            {
                "UniProt": row.get("uniprot_id", ""),
                "Gene": row.get("gene_name", ""),
                "Score": round(float(row.get("score", 0.0)), 4),
            }
            for row in rows
        ],
        hide_index=True,
    )


def render_predictions(result: dict) -> None:
    st.markdown("### Nhãn GO dự đoán")
    render_go(result.get("go_predictions") or [])
    st.markdown("### Protein tương tự")
    render_similar(result.get("similar_proteins") or [])


def render_cluster(cluster: dict | None) -> None:
    if not cluster:
        st.info("Protein không có trong bảng cụm Leiden.")
        return
    first = st.columns(4)
    first[0].metric("Cluster ID", cluster.get("cluster_id", "-"))
    first[1].metric("Kích thước", cluster.get("size", "-"))
    first[2].metric("Bậc (degree)", cluster.get("degree", "-"))
    first[3].metric(
        "Tỉ lệ gene bệnh",
        f"{float(cluster.get('disease_ratio', 0.0)):.2f}",
    )
    second = st.columns(4)
    second[0].metric("Mật độ", f"{float(cluster.get('density', 0.0)):.4f}")
    second[1].metric("Số gene bệnh", cluster.get("n_disease_genes", "-"))
    second[2].metric(
        "Có gene bệnh", "Có" if cluster.get("has_disease_gene") else "Không"
    )
    second[3].metric(
        "Bất thường", "Có" if cluster.get("is_abnormal") else "Không"
    )
    st.write("**Top GO terms:**", cluster.get("top_go_terms") or "—")
    if cluster.get("is_abnormal"):
        st.warning(f"Cụm bất thường: {cluster.get('reason') or 'không rõ lý do'}")


def health_banner() -> str:
    st.sidebar.header("Trạng thái API")
    base_url = st.sidebar.text_input("API base URL", value=DEFAULT_BASE_URL).strip()
    base_url = base_url or DEFAULT_BASE_URL
    if st.sidebar.button("Kiểm tra lại /health"):
        fetch_health.clear()
        st.rerun()

    health, error = fetch_health(base_url)
    if error:
        st.sidebar.error(f"{error['code']}: {error['message']}")
    elif health and health.get("status") == "ok":
        st.sidebar.success("API sẵn sàng")
    else:
        st.sidebar.warning("API chưa sẵn sàng")

    if health:
        services = health.get("services") or {}
        milvus = services.get("milvus") or {}
        janusgraph = services.get("janusgraph") or {}
        st.sidebar.caption(
            f"Milvus: {milvus.get('status', '?')} "
            f"({milvus.get('records', '?')} bản ghi)"
        )
        st.sidebar.caption(
            f"JanusGraph: {janusgraph.get('status', '?')} "
            f"({janusgraph.get('proteins', '?')} protein)"
        )

    st.sidebar.divider()
    st.sidebar.header("Gợi ý demo")
    st.sidebar.markdown(
        "- `P04637` (TP53, cấu hình D, có cụm)\n"
        "- `A0A024RBG1` (cấu hình B, cụm `null`)\n"
        "- File mẫu: `ingestion/data/raw/P04637/pdb_9C5S.cif`\n\n"
        "Dữ liệu demo gồm 100 protein."
    )
    return base_url


def main() -> None:
    st.title("Protein3D-PPI-DeepFRI — Demo UI")
    st.caption("Gọi API PPD-20 để dự đoán GO, tìm protein tương tự, xem lân cận và cụm Leiden.")

    base_url = health_banner()
    client = ApiClient(base_url)

    tab_predict, tab_structure, tab_cluster, tab_therapeutics = st.tabs(
        ["Theo UniProt ID", "Upload cấu trúc", "Cụm Leiden", "Thuốc & độc tính"]
    )

    with tab_predict:
        st.subheader("Dự đoán theo UniProt ID")
        with st.form("predict_form"):
            uid = st.text_input("UniProt ID", value="P04637", key="predict_uid")
            top_k = st.number_input(
                "top_k (số GO mỗi namespace và số protein tương tự)",
                min_value=1,
                max_value=100,
                value=10,
                step=1,
                key="predict_top_k",
            )
            predict_submitted = st.form_submit_button("Dự đoán")
        if predict_submitted:
            message = validate_uniprot_id(uid)
            if message:
                st.warning(message)
            else:
                try:
                    with st.spinner("Đang gọi /predict..."):
                        result = client.predict(uid, int(top_k))
                except ApiClientError as exc:
                    show_api_error(exc)
                else:
                    st.success(
                        f"{result.get('uniprot_id')} — "
                        f"{result.get('gene_name') or 'không rõ tên gene'} "
                        f"({result.get('model_version', '')})"
                    )
                    render_predictions(result)
                    st.markdown("### Cụm Leiden")
                    render_cluster(result.get("cluster"))

        st.divider()
        st.subheader("Protein lân cận (PPI)")
        with st.form("neighbors_form"):
            neighbor_uid = st.text_input(
                "UniProt ID", value="P04637", key="neighbors_uid"
            )
            hops = st.selectbox("Số bậc (hops)", options=[1, 2], index=0, key="neighbors_hops")
            limit = st.number_input(
                "limit",
                min_value=1,
                max_value=100,
                value=20,
                step=1,
                key="neighbors_limit",
            )
            neighbors_submitted = st.form_submit_button("Xem lân cận")
        if neighbors_submitted:
            message = validate_uniprot_id(neighbor_uid)
            if message:
                st.warning(message)
            else:
                try:
                    with st.spinner("Đang gọi /neighbors..."):
                        result = client.neighbors(neighbor_uid, int(hops), int(limit))
                except ApiClientError as exc:
                    show_api_error(exc)
                else:
                    rows = result.get("neighbors") or []
                    if not rows:
                        st.info("Không có protein lân cận (protein không có cạnh PPI).")
                    else:
                        st.caption(
                            f"{result.get('uniprot_id')} — hops={result.get('hops')}"
                        )
                        st.dataframe(
                            [
                                {
                                    "UniProt": row.get("uniprot_id", ""),
                                    "Gene": row.get("gene_name", ""),
                                    "Score": row.get("score", 0),
                                }
                                for row in rows
                            ],
                            hide_index=True,
                        )

    with tab_structure:
        st.subheader("Dự đoán từ file cấu trúc")
        st.caption(
            f"Nhận .pdb/.cif/.mmcif, tối đa {MAX_UPLOAD_BYTES // (1024 * 1024)} MB, "
            "cắt ở 1500 residue. Lần upload đầu có thể mất ~20 giây do nạp model DeepFRI."
        )
        with st.form("structure_form"):
            uploaded = st.file_uploader(
                "File cấu trúc",
                type=["pdb", "cif", "mmcif"],
                key="structure_file",
            )
            structure_top_k = st.number_input(
                "top_k",
                min_value=1,
                max_value=100,
                value=10,
                step=1,
                key="structure_top_k",
            )
            store = st.checkbox(
                "Ghi kết quả vào Milvus (store=true)",
                value=False,
                key="structure_store",
            )
            structure_uid = st.text_input(
                "uniprot_id (bắt buộc khi store=true)",
                value="",
                key="structure_uid",
            )
            structure_submitted = st.form_submit_button("Dự đoán cấu trúc")
        if structure_submitted:
            if uploaded is None:
                st.warning("Chưa chọn file cấu trúc.")
            else:
                filename = uploaded.name
                content = uploaded.getvalue()
                message = validate_structure_upload(
                    filename, content, store, structure_uid
                )
                if message:
                    st.warning(message)
                else:
                    try:
                        with st.spinner("Đang phân tích cấu trúc và chạy DeepFRI..."):
                            result = client.predict_structure(
                                filename,
                                content,
                                int(structure_top_k),
                                store=bool(store),
                                uniprot_id=structure_uid.strip() or None,
                            )
                    except ApiClientError as exc:
                        show_api_error(exc)
                    else:
                        truncated = " (đã cắt)" if result.get("truncated") else ""
                        st.success(
                            f"{result.get('filename', filename)} — "
                            f"{result.get('length', '?')} residue{truncated}"
                        )
                        st.caption(
                            f"model_version: {result.get('model_version', '?')} · "
                            f"stored: {result.get('stored')}"
                        )
                        render_predictions(result)

    with tab_cluster:
        st.subheader("Cụm Leiden")
        with st.form("cluster_form"):
            cluster_uid = st.text_input(
                "UniProt ID", value="P04637", key="cluster_uid"
            )
            cluster_submitted = st.form_submit_button("Xem cụm")
        if cluster_submitted:
            message = validate_uniprot_id(cluster_uid)
            if message:
                st.warning(message)
            else:
                try:
                    with st.spinner("Đang gọi /cluster..."):
                        result = client.cluster(cluster_uid)
                except ApiClientError as exc:
                    show_api_error(exc)
                else:
                    st.write(
                        f"**{result.get('uniprot_id', cluster_uid.strip())}** — "
                        f"{result.get('gene_name') or 'không rõ tên gene'}"
                    )
                    render_cluster(result.get("cluster"))

    with tab_therapeutics:
        st.subheader("PPD-22 — Độc tính, tương tác thuốc và sàng lọc")
        st.caption(
            "Gọi API PPD-22: /predict/toxicity (ESM-2 + MLP), /predict/dti "
            "(ESM-2 + Morgan fingerprint + MLP) và /drugs/screen (AutoDock Vina)."
        )

        st.markdown("### Dự đoán độc tính protein")
        with st.form("toxicity_form"):
            tox_sequence = st.text_area(
                "Chuỗi protein (20 amino acid chuẩn)",
                value="",
                height=120,
                placeholder="Dán chuỗi protein, ví dụ MKVLAAGIVGLNLGGK...",
                key="tox_sequence",
            )
            tox_submitted = st.form_submit_button("Dự đoán độc tính")
        if tox_submitted:
            message = validate_sequence(tox_sequence)
            if message:
                st.warning(message)
            else:
                try:
                    with st.spinner("Đang gọi /predict/toxicity..."):
                        result = client.predict_toxicity(tox_sequence)
                except ApiClientError as exc:
                    show_api_error(exc)
                else:
                    cols = st.columns(3)
                    cols[0].metric(
                        "Xác suất độc", f"{float(result.get('probability', 0.0)):.4f}"
                    )
                    cols[1].metric(
                        "Nhãn",
                        "Độc" if result.get("is_toxic") else "Không độc",
                    )
                    cols[2].metric(
                        "Ngưỡng", f"{float(result.get('threshold', 0.5)):.2f}"
                    )
                    st.caption(
                        f"{result.get('sequence_length', '?')} aa · "
                        f"model: {result.get('model_version', '?')}"
                    )

        st.divider()
        st.markdown("### Tương tác thuốc – protein (DTI)")
        with st.form("dti_form"):
            dti_smiles = st.text_input(
                "SMILES thuốc",
                value="CC(=O)Oc1ccccc1C(=O)O",
                key="dti_smiles",
            )
            dti_sequence = st.text_area(
                "Chuỗi protein đích",
                value="",
                height=120,
                placeholder="Dán chuỗi protein đích...",
                key="dti_sequence",
            )
            dti_submitted = st.form_submit_button("Dự đoán tương tác")
        if dti_submitted:
            message = validate_smiles_input(dti_smiles) or validate_sequence(dti_sequence)
            if message:
                st.warning(message)
            else:
                try:
                    with st.spinner("Đang gọi /predict/dti..."):
                        result = client.predict_dti(dti_smiles, dti_sequence)
                except ApiClientError as exc:
                    show_api_error(exc)
                else:
                    cols = st.columns(3)
                    cols[0].metric("pKd dự đoán", f"{float(result.get('pkd', 0.0)):.3f}")
                    cols[1].metric(
                        "Tương tác",
                        "Có (active)" if result.get("active") else "Không",
                    )
                    cols[2].metric(
                        "Ngưỡng pKd", f"{float(result.get('threshold', 7.0)):.2f}"
                    )
                    st.caption(
                        f"{result.get('sequence_length', '?')} aa · "
                        f"model: {result.get('model_version', '?')}"
                    )

        st.divider()
        st.markdown("### Sàng lọc thuốc (docking Vina, EGFR P00533)")
        st.caption(
            "Mỗi thuốc mất khoảng 55 giây trên 4 core; chọn 2–3 thuốc để demo nhanh."
        )
        with st.form("screen_form"):
            screen_drugs = st.multiselect(
                "Thuốc trong thư viện demo",
                options=list(THERAPEUTICS_DRUGS),
                default=["dacomitinib", "gefitinib", "amoxicillin"],
                key="screen_drugs",
            )
            screen_refresh = st.checkbox(
                "Chuẩn bị lại receptor/ligand (refresh)",
                value=False,
                key="screen_refresh",
            )
            screen_submitted = st.form_submit_button("Chạy sàng lọc")
        if screen_submitted:
            if not screen_drugs:
                st.warning("Chọn ít nhất một thuốc.")
            else:
                try:
                    with st.spinner(
                        "Đang chạy docking Vina (có thể mất vài phút)..."
                    ):
                        result = client.screen_drugs(
                            drugs=screen_drugs,
                            limit=len(screen_drugs),
                            refresh=bool(screen_refresh),
                        )
                except ApiClientError as exc:
                    show_api_error(exc)
                else:
                    st.success(
                        f"{result.get('target_name', '?')} ({result.get('target_uniprot', '?')}) — "
                        f"{result.get('n_drugs_docked', 0)}/{result.get('n_drugs_requested', 0)} thuốc, "
                        f"{float(result.get('duration_seconds', 0.0)):.1f} giây"
                    )
                    rows = result.get("results") or []
                    if rows:
                        st.dataframe(
                            [
                                {
                                    "Hạng": row.get("rank", 0),
                                    "Thuốc": row.get("drug_name", ""),
                                    "Ái lực (kcal/mol)": round(
                                        float(row.get("affinity_kcal_mol", 0.0)), 3
                                    ),
                                    "Pose": row.get("pose_file", ""),
                                }
                                for row in rows
                            ],
                            hide_index=True,
                        )
                    for item in result.get("failed") or []:
                        st.warning(
                            f"{item.get('drug', '?')}: {item.get('error', 'lỗi')}"
                        )


main()
