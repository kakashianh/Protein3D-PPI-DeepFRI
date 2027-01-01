"""Streamlit demo UI for the Protein3D-PPI-DeepFRI API (PPD-23 layout)."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pandas as pd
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
NAMESPACE_LABELS = {
    "MF": "Chức năng phân tử (MF)",
    "BP": "Quá trình sinh học (BP)",
    "CC": "Thành phần tế bào (CC)",
}
EXAMPLES = (
    ("P04637", "P04637 — TP53 (có cụm)"),
    ("A0A024RBG1", "A0A024RBG1 (không có cụm)"),
)
DEFAULT_BASE_URL = os.environ.get("API_BASE_URL", "http://127.0.0.1:8000")

st.set_page_config(
    page_title="Protein3D-PPI-DeepFRI",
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
    st.error(f"Không lấy được kết quả. Mã lỗi {exc.code}: {exc.message}")


def render_bar_chart(
    rows: list[tuple[str, float]],
    value_label: str,
    color: str | None = None,
) -> None:
    """Draw a horizontal bar chart that keeps the given order."""

    if not rows:
        return
    data = pd.DataFrame(
        {value_label: [float(value) for _, value in rows]},
        index=[str(label) for label, _ in rows],
    )
    if color:
        st.bar_chart(
            data, horizontal=True, sort=False, x_label=value_label, color=color
        )
    else:
        st.bar_chart(data, horizontal=True, sort=False, x_label=value_label)


def render_go_charts(go_predictions: list[dict]) -> None:
    """Show one bar chart per GO namespace plus one full table."""

    if not go_predictions:
        st.info("Không có nhãn GO dự đoán.")
        return
    by_namespace: dict[str, list[dict]] = {name: [] for name in NAMESPACES}
    for item in go_predictions:
        namespace = str(item.get("namespace") or "").upper()
        if namespace in by_namespace:
            by_namespace[namespace].append(item)

    columns = st.columns(3)
    for column, namespace in zip(columns, NAMESPACES):
        with column:
            items = sorted(
                by_namespace[namespace],
                key=lambda row: float(row.get("score", 0.0)),
                reverse=True,
            )
            st.markdown(f"**{NAMESPACE_LABELS[namespace]}**")
            if not items:
                st.caption("Không có nhãn.")
                continue
            top = items[:5]
            rows = [
                (row.get("name") or row.get("go_id", ""), float(row.get("score", 0.0)))
                for row in top
            ]
            render_bar_chart(rows, "Điểm", color="#2a7ab0")
            st.caption(f"Hiện 5 / {len(items)} nhãn.")

    all_rows = sorted(
        go_predictions, key=lambda row: float(row.get("score", 0.0)), reverse=True
    )
    with st.expander("Xem bảng nhãn GO đầy đủ"):
        st.dataframe(
            [
                {
                    "Mã GO": row.get("go_id", ""),
                    "Tên": row.get("name", ""),
                    "Nhóm": NAMESPACE_LABELS.get(
                        str(row.get("namespace") or "").upper(),
                        str(row.get("namespace") or ""),
                    ),
                    "Điểm": round(float(row.get("score", 0.0)), 4),
                }
                for row in all_rows
            ],
            hide_index=True,
        )


def render_similar(rows: list[dict]) -> None:
    """Show the similar proteins as a bar chart and a full table."""

    if not rows:
        st.info("Không có protein tương tự.")
        return
    sorted_rows = sorted(
        rows, key=lambda row: float(row.get("score", 0.0)), reverse=True
    )
    top = sorted_rows[:5]
    render_bar_chart(
        [
            (
                row.get("gene_name") or row.get("uniprot_id", ""),
                float(row.get("score", 0.0)),
            )
            for row in top
        ],
        "Điểm",
        color="#2a7ab0",
    )
    with st.expander("Xem bảng protein tương tự đầy đủ"):
        st.dataframe(
            [
                {
                    "Mã UniProt": row.get("uniprot_id", ""),
                    "Gene": row.get("gene_name", ""),
                    "Điểm": round(float(row.get("score", 0.0)), 4),
                }
                for row in sorted_rows
            ],
            hide_index=True,
        )


def render_cluster(cluster: dict | None) -> None:
    """Show Leiden cluster stats with numbers and a ratio bar."""

    if not cluster:
        st.info("Protein này chưa có trong bảng cụm.")
        return
    first = st.columns(4)
    first[0].metric("Mã cụm", cluster.get("cluster_id", "-"))
    first[1].metric("Số thành viên", cluster.get("size", "-"))
    first[2].metric("Số kết nối", cluster.get("degree", "-"))
    first[3].metric("Số gene bệnh", cluster.get("n_disease_genes", "-"))

    ratio = min(max(float(cluster.get("disease_ratio", 0.0)), 0.0), 1.0)
    st.markdown("**Tỉ lệ gene bệnh**")
    st.progress(ratio, text=f"{ratio:.0%}")

    second = st.columns(4)
    second[0].metric("Độ liên kết", f"{float(cluster.get('density', 0.0)):.4f}")
    second[1].metric(
        "Có gene bệnh", "Có" if cluster.get("has_disease_gene") else "Không"
    )
    second[2].metric(
        "Cụm bất thường", "Có" if cluster.get("is_abnormal") else "Không"
    )
    st.write("**Nhãn GO nổi bật:**", cluster.get("top_go_terms") or "—")
    if cluster.get("is_abnormal"):
        st.warning(f"Cụm bất thường: {cluster.get('reason') or 'không rõ lý do'}")


def render_api_status(health: dict | None, error: dict | None) -> None:
    """Compact API status in the sidebar."""

    if error:
        st.sidebar.error(f"Không kết nối được API. Mã lỗi {error['code']}")
        return
    if (health or {}).get("status") == "ok":
        st.sidebar.success("API sẵn sàng")
    else:
        st.sidebar.warning("API chưa sẵn sàng")
    services = (health or {}).get("services") or {}
    for key, label in (("milvus", "Milvus"), ("janusgraph", "JanusGraph")):
        service = services.get(key) or {}
        ready = service.get("status") == "ok"
        st.sidebar.caption(
            f"{'🟢' if ready else '🔴'} {label}: {'sẵn sàng' if ready else 'chưa sẵn sàng'}"
        )


def sync_example(example_uid: str) -> None:
    """Fill the UniProt inputs with the chosen example when it changes."""

    if st.session_state.get("_last_example") == example_uid:
        return
    st.session_state["_last_example"] = example_uid
    for key in ("lookup_uid", "network_uid", "structure_uid", "dti_target_uid"):
        st.session_state[key] = example_uid


def render_sidebar() -> str:
    """Draw the sidebar and return the API base URL."""

    st.sidebar.header("Kết nối API")
    with st.sidebar.expander("Cài đặt nâng cao"):
        base_url = st.text_input(
            "Địa chỉ máy chủ API", value=DEFAULT_BASE_URL, key="api_base_url"
        ).strip()
    base_url = base_url or DEFAULT_BASE_URL
    if st.sidebar.button("Kiểm tra lại"):
        fetch_health.clear()
        st.rerun()

    health, error = fetch_health(base_url)
    render_api_status(health, error)

    st.sidebar.divider()
    st.sidebar.subheader("Ví dụ nhanh")
    example_uid = st.sidebar.selectbox(
        "Mã protein mẫu",
        options=[uid for uid, _ in EXAMPLES],
        format_func=lambda uid: dict(EXAMPLES).get(uid, uid),
        key="example_uid",
    )
    sync_example(example_uid)
    return base_url


def render_score_bar(value: float, text: str) -> None:
    """Progress bar clamped to 0..1."""

    st.progress(min(max(float(value), 0.0), 1.0), text=text)


def tab_lookup(client: ApiClient) -> None:
    st.subheader("Tra cứu protein theo mã UniProt")
    with st.form("lookup_form"):
        uid = st.text_input("Mã UniProt", key="lookup_uid")
        top_k = st.number_input(
            "Số kết quả mỗi nhóm",
            min_value=1,
            max_value=100,
            value=10,
            step=1,
            key="lookup_top_k",
            help="Số nhãn GO mỗi nhóm (MF/BP/CC) và số protein tương tự cần hiển thị.",
        )
        submitted = st.form_submit_button("Dự đoán")
    if not submitted:
        return
    message = validate_uniprot_id(uid)
    if message:
        st.warning(message)
        return
    try:
        with st.spinner("Đang dự đoán..."):
            result = client.predict(uid, int(top_k))
    except ApiClientError as exc:
        show_api_error(exc)
        return

    st.subheader(
        f"{result.get('uniprot_id') or uid.strip()} — "
        f"{result.get('gene_name') or 'không rõ tên gene'}"
    )
    st.markdown("### Nhãn GO dự đoán")
    render_go_charts(result.get("go_predictions") or [])
    st.markdown("### Protein tương tự")
    render_similar(result.get("similar_proteins") or [])
    st.markdown("### Cụm Leiden")
    render_cluster(result.get("cluster"))


def tab_structure(client: ApiClient) -> None:
    st.subheader("Phân tích file cấu trúc")
    st.caption(
        f"Nhận file .pdb, .cif hoặc .mmcif, tối đa {MAX_UPLOAD_BYTES // (1024 * 1024)} MB, "
        "cắt ở 1500 residue. Lần đầu có thể mất ~20 giây."
    )
    with st.form("structure_form"):
        uploaded = st.file_uploader(
            "File cấu trúc",
            type=["pdb", "cif", "mmcif"],
            key="structure_file",
        )
        top_k = st.number_input(
            "Số kết quả mỗi nhóm",
            min_value=1,
            max_value=100,
            value=10,
            step=1,
            key="structure_top_k",
            help="Số nhãn GO mỗi nhóm (MF/BP/CC) và số protein tương tự cần hiển thị.",
        )
        store = st.checkbox(
            "Lưu kết quả vào cơ sở dữ liệu",
            value=False,
            key="structure_store",
            help="Kết quả dự đoán sẽ được thêm vào cơ sở dữ liệu protein tương tự.",
        )
        structure_uid = st.text_input(
            "Mã UniProt (cần khi lưu kết quả)",
            key="structure_uid",
        )
        submitted = st.form_submit_button("Phân tích")
    if not submitted:
        return
    if uploaded is None:
        st.warning("Chưa chọn file cấu trúc.")
        return
    filename = uploaded.name
    content = uploaded.getvalue()
    message = validate_structure_upload(filename, content, store, structure_uid)
    if message:
        st.warning(message)
        return
    try:
        with st.spinner("Đang phân tích cấu trúc..."):
            result = client.predict_structure(
                filename,
                content,
                int(top_k),
                store=bool(store),
                uniprot_id=structure_uid.strip() or None,
            )
    except ApiClientError as exc:
        show_api_error(exc)
        return
    truncated = " (đã cắt)" if result.get("truncated") else ""
    st.success(
        f"{result.get('filename', filename)} — {result.get('length', '?')} residue{truncated}"
    )
    st.markdown("### Nhãn GO dự đoán")
    render_go_charts(result.get("go_predictions") or [])
    st.markdown("### Protein tương tự")
    render_similar(result.get("similar_proteins") or [])


def tab_network(client: ApiClient) -> None:
    st.subheader("Mạng tương tác protein – protein")
    with st.form("network_form"):
        uid = st.text_input("Mã UniProt", key="network_uid")
        hops = st.selectbox(
            "Số bậc",
            options=[1, 2],
            index=0,
            key="network_hops",
            help="Bậc 1 là protein tương tác trực tiếp; bậc 2 thêm protein tương tác gián tiếp.",
        )
        limit = st.number_input(
            "Giới hạn",
            min_value=1,
            max_value=100,
            value=20,
            step=1,
            key="network_limit",
            help="Số protein liên quan tối đa cần hiển thị.",
        )
        submitted = st.form_submit_button("Xem mạng")
    if not submitted:
        return
    message = validate_uniprot_id(uid)
    if message:
        st.warning(message)
        return
    try:
        with st.spinner("Đang tìm protein liên quan..."):
            result = client.neighbors(uid, int(hops), int(limit))
    except ApiClientError as exc:
        show_api_error(exc)
        return
    rows = result.get("neighbors") or []
    if not rows:
        st.info("Protein này không có kết nối trong mạng.")
        return
    sorted_rows = sorted(rows, key=lambda row: float(row.get("score", 0) or 0), reverse=True)
    st.caption(
        f"{result.get('uniprot_id') or uid.strip()} — "
        f"{len(sorted_rows)} protein liên quan, {result.get('hops', hops)} bậc"
    )
    top = sorted_rows[:10]
    render_bar_chart(
        [
            (
                row.get("gene_name") or row.get("uniprot_id", ""),
                float(row.get("score", 0) or 0),
            )
            for row in top
        ],
        "Điểm",
        color="#2a7ab0",
    )
    with st.expander("Xem bảng protein liên quan đầy đủ"):
        st.dataframe(
            [
                {
                    "Mã UniProt": row.get("uniprot_id", ""),
                    "Gene": row.get("gene_name", ""),
                    "Điểm": row.get("score", 0),
                }
                for row in sorted_rows
            ],
            hide_index=True,
        )


def tab_therapeutics(client: ApiClient) -> None:
    sub_toxicity, sub_dti, sub_screen = st.tabs(
        ["Độc tính protein", "Tương tác thuốc – protein", "Sàng lọc thuốc"]
    )
    with sub_toxicity:
        st.subheader("Dự đoán độc tính protein")
        st.caption("Dán chuỗi protein dài tối đa 2000 amino acid.")
        with st.form("toxicity_form"):
            sequence = st.text_area(
                "Chuỗi protein",
                value="",
                height=120,
                placeholder="Ví dụ: MKVLAAGIVGLNLGGK...",
                key="tox_sequence",
            )
            toxicity_submitted = st.form_submit_button("Dự đoán độc tính")
        if toxicity_submitted:
            message = validate_sequence(sequence)
            if message:
                st.warning(message)
            else:
                try:
                    with st.spinner("Đang dự đoán..."):
                        result = client.predict_toxicity(sequence)
                except ApiClientError as exc:
                    show_api_error(exc)
                else:
                    probability = float(result.get("probability", 0.0))
                    threshold = float(result.get("threshold", 0.5))
                    is_toxic = bool(result.get("is_toxic"))
                    columns = st.columns(3)
                    columns[0].metric("Xác suất độc", f"{probability:.4f}")
                    columns[1].metric(
                        "Kết luận", "Độc" if is_toxic else "Không độc"
                    )
                    columns[2].metric("Ngưỡng", f"{threshold:.2f}")
                    render_score_bar(
                        probability, f"Xác suất độc: {probability:.0%}"
                    )
                    if is_toxic:
                        st.error("Protein có khả năng độc.")
                    else:
                        st.success("Protein không có dấu hiệu độc.")
                    st.caption(
                        f"Độ dài chuỗi: {result.get('sequence_length', '?')} aa"
                    )

    with sub_dti:
        st.subheader("Dự đoán tương tác thuốc – protein")
        with st.form("dti_form"):
            smiles = st.text_input(
                "SMILES của thuốc",
                value="CC(=O)Oc1ccccc1C(=O)O",
                key="dti_smiles",
                help="Chuỗi SMILES mô tả cấu trúc hóa học của thuốc; ví dụ trên là aspirin.",
            )
            sequence = st.text_area(
                "Chuỗi protein đích",
                value="",
                height=120,
                placeholder="Dán chuỗi protein đích...",
                key="dti_sequence",
            )
            dti_submitted = st.form_submit_button("Dự đoán tương tác")
        if dti_submitted:
            message = validate_smiles_input(smiles) or validate_sequence(sequence)
            if message:
                st.warning(message)
            else:
                try:
                    with st.spinner("Đang dự đoán..."):
                        result = client.predict_dti(smiles, sequence)
                except ApiClientError as exc:
                    show_api_error(exc)
                else:
                    pkd = float(result.get("pkd", 0.0))
                    threshold = float(result.get("threshold", 7.0))
                    active = bool(result.get("active"))
                    columns = st.columns(3)
                    columns[0].metric("pKd dự đoán", f"{pkd:.3f}")
                    columns[1].metric(
                        "Kết luận", "Có tương tác" if active else "Không có tương tác"
                    )
                    columns[2].metric("Ngưỡng pKd", f"{threshold:.2f}")
                    render_score_bar(
                        pkd / 10.0,
                        f"pKd: {pkd:.2f} (ngưỡng {threshold:.2f})",
                    )
                    if active:
                        st.success("Thuốc có tương tác với protein đích.")
                    else:
                        st.info("Thuốc không có tương tác rõ với protein đích.")
                    st.caption(
                        f"Độ dài chuỗi: {result.get('sequence_length', '?')} aa"
                    )

    with sub_screen:
        st.subheader("Sàng lọc thuốc bằng mô phỏng docking")
        st.caption(
            "Mỗi thuốc mất khoảng 55 giây. Chọn 2–3 thuốc để demo nhanh."
        )
        with st.form("screen_form"):
            drugs = st.multiselect(
                "Thuốc trong thư viện demo",
                options=list(THERAPEUTICS_DRUGS),
                default=["dacomitinib", "gefitinib", "amoxicillin"],
                key="screen_drugs",
                help="Danh sách thuốc có sẵn để sàng lọc trên protein đích EGFR (P00533).",
            )
            refresh = st.checkbox(
                "Chuẩn bị lại cấu trúc thuốc",
                value=False,
                key="screen_refresh",
                help="Tính lại cấu trúc thuốc và protein trước khi docking. Chậm hơn nhưng dùng khi kết quả cũ bị lỗi.",
            )
            screen_submitted = st.form_submit_button("Chạy sàng lọc")
        if screen_submitted:
            if not drugs:
                st.warning("Chọn ít nhất một thuốc.")
            else:
                try:
                    with st.spinner("Đang chạy mô phỏng (có thể mất vài phút)..."):
                        result = client.screen_drugs(
                            drugs=drugs,
                            limit=len(drugs),
                            refresh=bool(refresh),
                        )
                except ApiClientError as exc:
                    show_api_error(exc)
                else:
                    st.success(
                        f"{result.get('target_name', '?')} "
                        f"({result.get('target_uniprot', '?')}) — "
                        f"{result.get('n_drugs_docked', 0)}/"
                        f"{result.get('n_drugs_requested', 0)} thuốc xong trong "
                        f"{float(result.get('duration_seconds', 0.0)):.1f} giây"
                    )
                    rows = sorted(
                        result.get("results") or [],
                        key=lambda row: int(row.get("rank", 0)),
                    )
                    if rows:
                        st.markdown("### Ái lực liên kết theo hạng")
                        render_bar_chart(
                            [
                                (
                                    row.get("drug_name", ""),
                                    float(row.get("affinity_kcal_mol", 0.0)),
                                )
                                for row in rows
                            ],
                            "Ái lực (kcal/mol)",
                            color="#2a7ab0",
                        )
                        st.caption(
                            "Ái lực càng âm thì thuốc gắn càng mạnh."
                        )
                        with st.expander("Xem bảng kết quả đầy đủ"):
                            st.dataframe(
                                [
                                    {
                                        "Hạng": row.get("rank", 0),
                                        "Thuốc": row.get("drug_name", ""),
                                        "Ái lực (kcal/mol)": round(
                                            float(
                                                row.get("affinity_kcal_mol", 0.0)
                                            ),
                                            3,
                                        ),
                                        "Tệp kết quả": row.get("pose_file", ""),
                                    }
                                    for row in rows
                                ],
                                hide_index=True,
                            )
                    for item in result.get("failed") or []:
                        st.warning(
                            f"Không chạy được {item.get('drug', '?')}: "
                            f"{item.get('error', 'lỗi')}"
                        )


def main() -> None:
    st.title("Protein3D-PPI-DeepFRI")
    st.caption(
        "Dự đoán chức năng protein, tìm protein tương tự, xem mạng tương tác, "
        "độc tính và tương tác thuốc."
    )

    base_url = render_sidebar()
    client = ApiClient(base_url)

    tab_predict, tab_structure_view, tab_network_view, tab_therapeutics_view = st.tabs(
        ["Tra cứu protein", "Phân tích cấu trúc", "Mạng tương tác", "Thuốc & độc tính"]
    )
    with tab_predict:
        tab_lookup(client)
    with tab_structure_view:
        tab_structure(client)
    with tab_network_view:
        tab_network(client)
    with tab_therapeutics_view:
        tab_therapeutics(client)


main()
