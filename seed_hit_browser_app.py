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


def target_gene_from_guide(guide_id: str) -> str:
    return re.sub(r"(?:_[0-9]+|g[0-9]+)$", "", str(guide_id))


def ucsc_url(chrom: str, start: int, end: int) -> str:
    return f"https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position={chrom}:{start}-{end}"


@st.cache_data(show_spinner="Loading seed hit table...")
def load_hits(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)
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


@st.cache_data(show_spinner="Loading DE table...")
def load_de(path: str) -> pd.DataFrame:
    usecols = [
        "guide_ID",
        "gene",
        "avg_log2FC",
        "p_val",
        "p_val_adj",
        "guide_cells",
        "nt_cells",
        "de_status",
    ]
    df = pd.read_csv(path, sep="\t", usecols=usecols)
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


def add_de(results: pd.DataFrame, de: Optional[pd.DataFrame]) -> pd.DataFrame:
    if de is None or de.empty or results.empty:
        return results
    return results.merge(de, on=["guide_ID", "promoter_gene"], how="left")


def filter_hits(df: pd.DataFrame, mode: str, query: str) -> pd.DataFrame:
    q = query.strip()
    if not q:
        return df.iloc[0:0]

    if mode == "Target Gene":
        return df[df["target_gene"].str.upper() == q.upper()]
    if mode == "Guide ID":
        return df[df["guide_ID"].str.upper() == q.upper()]
    if mode == "Guide Sequence":
        seq = re.sub(r"[^ACGTacgt]", "", q).upper()
        return df[df["guide_sequence"].str.upper() == seq]
    if mode == "Hit/Promoter Gene":
        return df[df["promoter_gene"].str.upper() == q.upper()]
    if mode == "Any Contains":
        q_upper = q.upper()
        mask = (
            df["target_gene"].str.upper().str.contains(q_upper, regex=False)
            | df["guide_ID"].str.upper().str.contains(q_upper, regex=False)
            | df["guide_sequence"].str.upper().str.contains(q_upper, regex=False)
            | df["promoter_gene"].str.upper().str.contains(q_upper, regex=False)
        )
        return df[mask]
    raise ValueError(f"Unknown search mode: {mode}")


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

    hits = load_hits(str(HITS_PATH))
    de_path = DE_GZ_PATH if DE_GZ_PATH.exists() else DE_TSV_PATH
    de_available = de_path.exists()
    de = load_de(str(de_path)) if de_available else None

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

    results = filter_hits(hits, mode, query)
    results = results[results["seed_length"] >= min_seed]
    if include_de:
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
