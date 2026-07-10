"""
Interactive browser for transcript-TSS seed hit tables.

Run from repo root:
  streamlit run seed_hit_browser_app.py
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Optional

import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parent
HITS_PATH = ROOT / "outputs" / "guestlist_seed_hits.hg38_transcript_tss2500.longest_seed12_20.csv.gz"
DE_GZ_PATH = ROOT / "outputs" / "guide_seed_de.hg38_transcript_tss2500.seed12_20.tsv.gz"
DE_TSV_PATH = ROOT / "outputs" / "guide_seed_de.hg38_transcript_tss2500.seed12_20.tsv"
CHUNKSIZE = 100_000
MAX_QUERY_ROWS = 250_000


def target_gene_from_guide(guide_id: str) -> str:
    return re.sub(r"(?:_[0-9]+|g[0-9]+)$", "", str(guide_id))


def ucsc_url(chrom: str, start: int, end: int) -> str:
    return f"https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position={chrom}:{start}-{end}"


HIT_USECOLS = [
    "guide_ID",
    "guide_sequence",
    "seed_length",
    "seed_sequence",
    "chr",
    "protospacer_start",
    "protospacer_end",
    "strand",
    "pam",
    "pam_start",
    "pam_end",
    "protospacer",
    "promoter_gene",
    "tss_distance",
]

HIT_DTYPES = {
    "guide_ID": "string",
    "guide_sequence": "string",
    "seed_sequence": "string",
    "chr": "string",
    "strand": "string",
    "pam": "string",
    "protospacer": "string",
    "promoter_gene": "string",
}

DE_USECOLS = [
    "guide_ID",
    "gene",
    "avg_log2FC",
    "p_val",
    "p_val_adj",
    "guide_cells",
    "nt_cells",
    "de_status",
]

DE_DTYPES = {
    "guide_ID": "string",
    "gene": "string",
    "de_status": "string",
}


def finalize_hits(df: pd.DataFrame) -> pd.DataFrame:
    numeric_cols = [
        "seed_length",
        "protospacer_start",
        "protospacer_end",
        "pam_start",
        "pam_end",
        "tss_distance",
    ]
    for col in numeric_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df["target_gene"] = df["guide_ID"].map(target_gene_from_guide)
    df["locus"] = (
        df["chr"].astype(str)
        + ":"
        + df["protospacer_start"].astype("Int64").astype(str)
        + "-"
        + df["protospacer_end"].astype("Int64").astype(str)
    )
    df["ucsc_url"] = [
        ucsc_url(chrom, int(start), int(end))
        for chrom, start, end in zip(df["chr"], df["protospacer_start"], df["protospacer_end"])
    ]
    return df


def filter_hit_chunk(df: pd.DataFrame, mode: str, query: str, min_seed: int) -> pd.DataFrame:
    df["seed_length"] = pd.to_numeric(df["seed_length"], errors="coerce")
    df = df[df["seed_length"] >= min_seed]
    if df.empty:
        return df

    q = query.strip()
    if not q:
        return df.iloc[0:0]

    guide_id = df["guide_ID"].astype("string")
    guide_sequence = df["guide_sequence"].astype("string")
    promoter_gene = df["promoter_gene"].astype("string")

    if mode == "Target Gene":
        target_gene = guide_id.map(target_gene_from_guide)
        return df[target_gene.str.upper() == q.upper()]
    if mode == "Guide ID":
        return df[guide_id.str.upper() == q.upper()]
    if mode == "Guide Sequence":
        seq = re.sub(r"[^ACGTacgt]", "", q).upper()
        return df[guide_sequence.str.upper() == seq]
    if mode == "Hit/Promoter Gene":
        return df[promoter_gene.str.upper() == q.upper()]
    if mode == "Any Contains":
        q_upper = q.upper()
        target_gene = guide_id.map(target_gene_from_guide)
        mask = (
            target_gene.str.upper().str.contains(q_upper, regex=False, na=False)
            | guide_id.str.upper().str.contains(q_upper, regex=False, na=False)
            | guide_sequence.str.upper().str.contains(q_upper, regex=False, na=False)
            | promoter_gene.str.upper().str.contains(q_upper, regex=False, na=False)
        )
        return df[mask]
    raise ValueError(f"Unknown search mode: {mode}")


@st.cache_data(show_spinner="Searching seed hits...")
def query_hits(path: str, mode: str, query: str, min_seed: int) -> pd.DataFrame:
    parts = []
    total_rows = 0
    for chunk in pd.read_csv(path, usecols=HIT_USECOLS, dtype=HIT_DTYPES, chunksize=CHUNKSIZE):
        filtered = filter_hit_chunk(chunk, mode, query, min_seed)
        if filtered.empty:
            continue
        parts.append(filtered)
        total_rows += len(filtered)
        if total_rows >= MAX_QUERY_ROWS:
            break

    if not parts:
        return pd.DataFrame(columns=HIT_USECOLS + ["target_gene", "locus", "ucsc_url"])
    return finalize_hits(pd.concat(parts, ignore_index=True).head(MAX_QUERY_ROWS))


def format_de(df: pd.DataFrame) -> pd.DataFrame:
    df = df.rename(
        columns={
            "gene": "promoter_gene",
            "avg_log2FC": "de_log2fc",
            "p_val": "de_p_val",
            "p_val_adj": "de_p_adj",
            "guide_cells": "guide_cells",
            "nt_cells": "nt_cells",
        }
    )
    for col in ["de_log2fc", "de_p_val", "de_p_adj", "guide_cells", "nt_cells"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df["status_rank"] = df["de_status"].astype(str).str.startswith("ok").map({True: 0, False: 1})
    df = df.sort_values(["guide_ID", "promoter_gene", "status_rank", "de_p_adj"])
    return df.drop_duplicates(["guide_ID", "promoter_gene"], keep="first").drop(columns=["status_rank"])


@st.cache_data(show_spinner="Loading matching DE rows...")
def query_de(path: str, guide_ids: tuple[str, ...], promoter_genes: tuple[str, ...]) -> pd.DataFrame:
    if not guide_ids or not promoter_genes:
        return pd.DataFrame()

    guide_set = set(guide_ids)
    gene_set = set(promoter_genes)
    parts = []
    for chunk in pd.read_csv(
        path,
        sep="\t",
        usecols=DE_USECOLS,
        dtype=DE_DTYPES,
        chunksize=CHUNKSIZE,
    ):
        filtered = chunk[chunk["guide_ID"].isin(guide_set) & chunk["gene"].isin(gene_set)]
        if not filtered.empty:
            parts.append(filtered)

    if not parts:
        return pd.DataFrame()
    return format_de(pd.concat(parts, ignore_index=True))


def add_de(results: pd.DataFrame, de: Optional[pd.DataFrame]) -> pd.DataFrame:
    if results.empty:
        return results
    if de is None or de.empty:
        out = results.copy()
        for col in ["de_log2fc", "de_p_val", "de_p_adj", "guide_cells", "nt_cells", "de_status"]:
            out[col] = pd.NA
        return out
    return results.merge(de, on=["guide_ID", "promoter_gene"], how="left")


def render_metric_row(results: pd.DataFrame) -> None:
    c1, c2, c3, c4, c5 = st.columns(5)
    c1.metric("Hit rows", f"{len(results):,}")
    c2.metric("Guides", f"{results['guide_ID'].nunique():,}")
    c3.metric("Hit genes", f"{results['promoter_gene'].nunique():,}")
    c4.metric("Max seed", int(results["seed_length"].max()) if len(results) else "-")
    if "de_status" in results.columns:
        c5.metric("DE rows", f"{results['de_status'].notna().sum():,}")
    else:
        c5.metric("DE rows", "-")


def main() -> None:
    st.set_page_config(page_title="Seed Hit Browser", layout="wide")
    st.title("Seed Hit Browser")
    st.caption("Showing the longest seed match per guide/site/promoter-gene hit.")

    if not HITS_PATH.exists():
        st.error(f"Missing seed hit table: {HITS_PATH}")
        return

    de_path = DE_GZ_PATH if DE_GZ_PATH.exists() else DE_TSV_PATH
    de_available = de_path.exists()

    with st.sidebar:
        st.subheader("Search")
        mode = st.selectbox(
            "Search by",
            ["Target Gene", "Guide ID", "Guide Sequence", "Hit/Promoter Gene", "Any Contains"],
        )
        query = st.text_input("Query", placeholder="AAAS, AAAS_1, or a 20 bp guide")
        min_seed = st.slider("Minimum longest seed length", 12, 20, 12)
        include_de = st.checkbox("Show DE columns", value=de_available, disabled=not de_available)
        max_rows = st.number_input("Max rows shown", min_value=100, max_value=200000, value=5000, step=500)
        sort_options = ["seed_length", "guide_ID", "promoter_gene", "tss_distance", "locus"]
        if include_de:
            sort_options.extend(["de_p_adj", "de_log2fc", "guide_cells"])
        sort_by = st.selectbox("Sort", sort_options)
        descending = st.checkbox("Descending", value=True)
        if not de_available:
            st.caption("DE table not found yet; seed-hit columns only.")
        st.caption(f"Query results are capped at {MAX_QUERY_ROWS:,} rows to keep the web app responsive.")

    if not query.strip():
        st.info("Enter a gene, guide ID, or guide sequence to view seed hits.")
        return

    results = query_hits(str(HITS_PATH), mode, query, int(min_seed))
    if include_de:
        de = query_de(
            str(de_path),
            tuple(sorted(results["guide_ID"].dropna().astype(str).unique())),
            tuple(sorted(results["promoter_gene"].dropna().astype(str).unique())),
        )
        results = add_de(results, de)

    if results.empty:
        st.info("Enter a gene, guide ID, or guide sequence to view seed hits.")
        return

    results = results.sort_values(
        by=[sort_by, "guide_ID", "promoter_gene", "chr", "protospacer_start"],
        ascending=[not descending, True, True, True, True],
    )

    st.subheader("Summary")
    render_metric_row(results)

    count_col1, count_col2 = st.columns(2)
    with count_col1:
        st.markdown("**Counts By Longest Seed Length**")
        seed_counts = (
            results.groupby("seed_length")
            .size()
            .rename("hits")
            .reset_index()
            .sort_values("seed_length", ascending=False)
        )
        st.dataframe(seed_counts, use_container_width=True, hide_index=True)
    with count_col2:
        st.markdown("**Counts By Guide**")
        agg_spec = {
            "hits": ("seed_length", "size"),
            "max_seed": ("seed_length", "max"),
            "hit_genes": ("promoter_gene", "nunique"),
        }
        if "guide_cells" in results.columns:
            agg_spec["guide_cells"] = ("guide_cells", "max")
            agg_spec["de_ok_rows"] = ("de_status", lambda x: int(x.astype(str).str.startswith("ok").sum()))
        guide_counts = results.groupby(["target_gene", "guide_ID", "guide_sequence"]).agg(**agg_spec).reset_index()
        guide_counts = guide_counts.sort_values(["max_seed", "hits"], ascending=False)
        st.dataframe(guide_counts, use_container_width=True, hide_index=True)

    st.subheader("Seed Hits")
    display_cols = [
        "target_gene",
        "guide_ID",
        "guide_sequence",
        "seed_length",
        "seed_sequence",
        "promoter_gene",
        "tss_distance",
        "locus",
        "de_log2fc",
        "de_p_adj",
        "guide_cells",
        "de_status",
        "strand",
        "pam",
        "pam_start",
        "pam_end",
        "protospacer",
        "ucsc_url",
    ]
    display_cols = [col for col in display_cols if col in results.columns]
    display = results.loc[:, display_cols].head(int(max_rows))
    st.dataframe(
        display,
        use_container_width=True,
        hide_index=True,
        column_config={
            "ucsc_url": st.column_config.LinkColumn("UCSC", display_text="open"),
        },
    )

    csv = results.loc[:, display_cols].to_csv(index=False).encode("utf-8")
    st.download_button(
        "Download Filtered Hits CSV",
        data=csv,
        file_name="seed_hits_filtered.csv",
        mime="text/csv",
    )


if __name__ == "__main__":
    main()
