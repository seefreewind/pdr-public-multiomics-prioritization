#!/usr/bin/env python3
"""Build Human Genomics Figure 2 from the project scRNA-seq AnnData object.

The figure is intentionally descriptive and sample-aware. It does not present
PDR differential expression, bulk validation, genetics, pathway enrichment, or
same-patient multimodal fusion.
"""

from __future__ import annotations

import csv
import math
import textwrap
from pathlib import Path

import anndata as ad
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import patches
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parent
DATA = ROOT / "data"
PROCESSED = DATA / "processed"
PANELS = ROOT / "panels"
OUTPUT = ROOT / "output"
REPORTS = ROOT / "reports"

SOURCES = {
    "adata": PROJECT / "data/processed/scrna_h5ad/pdr_fvm.final_annotation.h5ad",
    "raw_qc": PROJECT / "results/scrna/qc/raw_sample_qc_summary.csv",
    "filtered_qc": PROJECT / "results/scrna/qc/filtered_sample_qc_summary.csv",
    "filtering_report": PROJECT / "results/scrna/qc/filtering_report.md",
    "harmony_report": PROJECT / "results/scrna/qc/harmony_integration_report.md",
    "annotation": PROJECT / "results/scrna/annotation/final_cell_annotation_table.csv",
    "markers": PROJECT / "results/scrna/annotation/final_top100_markers_by_cluster.csv",
    "v7": PROJECT / "results/target_scoring/target_priority_v7_retina_twas.csv",
    "scrna_candidates": PROJECT / "results/target_scoring/scrna_candidate_genes_preliminary_filtered.csv",
    "manifest": PROJECT / "data/metadata/scrna_input_manifest.tsv",
}

CELLTYPE_ORDER = [
    "Fibroblast_myofibroblast",
    "Endothelial",
    "Pericyte_smooth_muscle",
    "Macrophage_microglia",
    "Muller_glia_like",
    "T_NK_cell",
    "B_plasma_cell",
]

CELLTYPE_LABELS = {
    "Fibroblast_myofibroblast": "Fibroblast/\nmyofibroblast",
    "Endothelial": "Endothelial",
    "Pericyte_smooth_muscle": "Pericyte/\nsmooth muscle",
    "Macrophage_microglia": "Macrophage/\nmicroglia",
    "Muller_glia_like": "Muller glia-\nlike",
    "T_NK_cell": "T/NK cell",
    "B_plasma_cell": "B/plasma cell",
}

CELLTYPE_COLORS = {
    "Fibroblast_myofibroblast": "#D66B5D",
    "Endothelial": "#4C9FBC",
    "Pericyte_smooth_muscle": "#7E6BB0",
    "Macrophage_microglia": "#D99A3A",
    "Muller_glia_like": "#68A875",
    "T_NK_cell": "#C56A9A",
    "B_plasma_cell": "#9C79B8",
    "Other_uncertain": "#A7A7A7",
}

DATASET_COLORS = {
    "GSE165784": "#4C78A8",
    "GSE245561": "#F2A65A",
    "PVR_excluded": "#B8B8B8",
}

MARKER_CANDIDATES = {
    "Fibroblast_myofibroblast": ["COL1A1", "COL1A2", "COL3A1", "FN1", "SPARC", "DCN", "LUM"],
    "Endothelial": ["PECAM1", "VWF", "EMCN", "KDR", "ESAM", "FLT1", "EGFL7"],
    "Pericyte_smooth_muscle": ["RGS5", "CSPG4", "MCAM", "ACTA2", "TAGLN", "MYH11"],
    "Macrophage_microglia": ["AIF1", "C1QB", "C1QC", "APOE", "TYROBP", "CTSB"],
    "Muller_glia_like": ["RLBP1", "GLUL", "SLC1A3", "VIM"],
    "T_NK_cell": ["CD3D", "CD3E", "NKG7", "TRAC", "IL7R"],
    "B_plasma_cell": ["MS4A1", "IGKC", "JCHAIN", "MZB1", "CD79A"],
}

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 7.5,
        "axes.linewidth": 0.65,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    }
)


def ensure_dirs() -> None:
    for path in [DATA, PROCESSED, PANELS, OUTPUT, REPORTS]:
        path.mkdir(parents=True, exist_ok=True)


def read_sources() -> tuple[ad.AnnData, dict[str, pd.DataFrame]]:
    missing = [str(p) for p in SOURCES.values() if not p.exists()]
    if missing:
        raise FileNotFoundError("Missing source files:\n" + "\n".join(missing))
    adata = ad.read_h5ad(SOURCES["adata"])
    dfs = {
        "raw_qc": pd.read_csv(SOURCES["raw_qc"]),
        "filtered_qc": pd.read_csv(SOURCES["filtered_qc"]),
        "annotation": pd.read_csv(SOURCES["annotation"]),
        "markers": pd.read_csv(SOURCES["markers"]),
        "v7": pd.read_csv(SOURCES["v7"]),
        "scrna_candidates": pd.read_csv(SOURCES["scrna_candidates"]),
        "manifest": pd.read_csv(SOURCES["manifest"], sep="\t"),
    }
    return adata, dfs


def label_celltype(x: str) -> str:
    return CELLTYPE_LABELS.get(x, str(x).replace("_", " "))


def gene_exists(adata: ad.AnnData, gene: str) -> bool:
    return gene in adata.var_names


def expression_vector(adata: ad.AnnData, gene: str) -> np.ndarray:
    idx = adata.var_names.get_loc(gene)
    x = adata.X[:, idx]
    if sparse.issparse(x):
        return np.asarray(x.toarray()).ravel()
    return np.asarray(x).ravel()


def summarize_expression(adata: ad.AnnData, genes: list[str], group_col: str = "final_cell_type") -> pd.DataFrame:
    obs = adata.obs[[group_col, "dataset", "sample_id"]].copy()
    rows = []
    for gene in genes:
        if not gene_exists(adata, gene):
            continue
        vec = expression_vector(adata, gene)
        obs_gene = obs.copy()
        obs_gene["expr"] = vec
        obs_gene["detected"] = vec > 0
        for ct in CELLTYPE_ORDER:
            sub = obs_gene[obs_gene[group_col].astype(str) == ct]
            if sub.empty:
                rows.append({"gene": gene, "cell_type": ct, "n_cells": 0, "pct_expressing": np.nan, "mean_expression": np.nan})
            else:
                rows.append(
                    {
                        "gene": gene,
                        "cell_type": ct,
                        "n_cells": len(sub),
                        "pct_expressing": 100 * float(sub["detected"].mean()),
                        "mean_expression": float(sub["expr"].mean()),
                    }
                )
    out = pd.DataFrame(rows)
    if not out.empty:
        out["z_mean_expression_by_gene"] = out.groupby("gene")["mean_expression"].transform(
            lambda s: (s - s.mean()) / (s.std(ddof=0) if s.std(ddof=0) > 0 else 1)
        )
    return out


def dataset_celltype_expression(adata: ad.AnnData, genes: list[str]) -> pd.DataFrame:
    obs_base = adata.obs[["final_cell_type", "dataset", "sample_id"]].copy()
    rows = []
    for gene in genes:
        if not gene_exists(adata, gene):
            continue
        vec = expression_vector(adata, gene)
        obs = obs_base.copy()
        obs["expr"] = vec
        obs["detected"] = vec > 0
        for dataset in sorted(obs["dataset"].astype(str).unique()):
            for ct in CELLTYPE_ORDER:
                sub = obs[(obs["dataset"].astype(str) == dataset) & (obs["final_cell_type"].astype(str) == ct)]
                rows.append(
                    {
                        "gene": gene,
                        "dataset": dataset,
                        "cell_type": ct,
                        "n_cells": int(len(sub)),
                        "n_samples": int(sub["sample_id"].nunique()) if len(sub) else 0,
                        "pct_expressing": 100 * float(sub["detected"].mean()) if len(sub) else np.nan,
                        "mean_expression": float(sub["expr"].mean()) if len(sub) else np.nan,
                    }
                )
    return pd.DataFrame(rows)


def sample_celltype_expression(adata: ad.AnnData, genes: list[str]) -> pd.DataFrame:
    """Sample-level descriptive summaries; cells are never used as replicates."""
    obs_base = adata.obs[["final_cell_type", "dataset", "sample_id"]].copy()
    rows = []
    for gene in genes:
        if not gene_exists(adata, gene):
            continue
        obs = obs_base.copy()
        obs["expr"] = expression_vector(adata, gene)
        obs["detected"] = obs["expr"] > 0
        for (dataset, sample_id, cell_type), sub in obs.groupby(["dataset", "sample_id", "final_cell_type"], observed=True):
            rows.append({"gene": gene, "dataset": dataset, "sample_id": sample_id, "cell_type": cell_type, "n_cells": len(sub), "pct_expressing": 100 * float(sub["detected"].mean()), "mean_expression": float(sub["expr"].mean())})
    return pd.DataFrame(rows)


def select_marker_genes(adata: ad.AnnData, max_per_type: int = 3) -> list[str]:
    selected = []
    for ct in CELLTYPE_ORDER:
        candidates = [g for g in MARKER_CANDIDATES.get(ct, []) if gene_exists(adata, g)]
        expr = summarize_expression(adata, candidates)
        ranked = []
        for gene in candidates:
            row = expr[(expr["gene"] == gene) & (expr["cell_type"] == ct)]
            if row.empty:
                continue
            ranked.append((gene, float(row["pct_expressing"].iloc[0]), float(row["mean_expression"].iloc[0])))
        ranked = sorted(ranked, key=lambda x: (x[1], x[2]), reverse=True)
        selected.extend([g for g, _, _ in ranked[:max_per_type]])
    return list(dict.fromkeys(selected))


def select_candidate_genes(adata: ad.AnnData, dfs: dict[str, pd.DataFrame], n: int = 12) -> list[str]:
    v7 = dfs["v7"].copy()
    v7 = v7[v7["n_scrna_clusters"].fillna(0).astype(float) > 0]
    v7 = v7.sort_values(["current_evidence_score_v7", "gene"], ascending=[False, True])
    genes = [g for g in v7["gene"].astype(str).tolist() if gene_exists(adata, g)]
    return list(dict.fromkeys(genes))[:n]


def build_processed_tables(adata: ad.AnnData, dfs: dict[str, pd.DataFrame]) -> dict[str, pd.DataFrame]:
    obs = adata.obs.copy()
    umap = pd.DataFrame(adata.obsm["X_umap"], columns=["UMAP1", "UMAP2"], index=adata.obs_names)
    umap = pd.concat([umap, obs[["dataset", "sample_id", "final_cell_type", "leiden_harmony_r0_8"]]], axis=1)
    umap.to_csv(PROCESSED / "figure2_umap_coordinates.csv")

    celltype_counts = (
        obs.groupby(["dataset", "sample_id", "final_cell_type"], observed=True)
        .size()
        .reset_index(name="n_cells")
        .sort_values(["dataset", "sample_id", "final_cell_type"])
    )
    celltype_counts.to_csv(PROCESSED / "figure2_sample_celltype_counts.csv", index=False)

    markers = select_marker_genes(adata)
    marker_matrix = summarize_expression(adata, markers)
    marker_matrix["gene_role"] = "cell_type_marker"
    marker_matrix.to_csv(PROCESSED / "figure2_marker_dotplot_matrix.csv", index=False)

    candidates = select_candidate_genes(adata, dfs)
    candidate_matrix = summarize_expression(adata, candidates)
    candidate_matrix["gene_rank_in_v7_available_scRNA"] = candidate_matrix["gene"].map({g: i + 1 for i, g in enumerate(candidates)})
    candidate_matrix.to_csv(PROCESSED / "figure2_candidate_gene_matrix.csv", index=False)
    candidate_matrix.to_csv(OUTPUT / "figure2_candidate_gene_matrix.csv", index=False)

    ds_expr = dataset_celltype_expression(adata, candidates)
    sample_expr = sample_celltype_expression(adata, candidates)
    sample_expr.to_csv(PROCESSED / "figure2_sample_celltype_expression.csv", index=False)
    dominant = []
    for gene in candidates:
        rows = ds_expr[ds_expr["gene"] == gene]
        full = candidate_matrix[candidate_matrix["gene"] == gene].sort_values("mean_expression", ascending=False)
        full_ct = full["cell_type"].iloc[0] if not full.empty else ""
        g_rows = {"gene": gene, "full_object_dominant_cell_type": full_ct}
        for dataset in ["GSE165784", "GSE245561"]:
            sub = rows[rows["dataset"] == dataset].sort_values("mean_expression", ascending=False)
            if sub.empty:
                g_rows[f"{dataset}_dominant_cell_type"] = "not_available"
                g_rows[f"{dataset}_dominant_mean_expression"] = np.nan
                g_rows[f"{dataset}_dominant_pct_expressing"] = np.nan
                g_rows[f"{dataset}_dominant_n_samples"] = 0
            else:
                r = sub.iloc[0]
                g_rows[f"{dataset}_dominant_cell_type"] = r["cell_type"]
                g_rows[f"{dataset}_dominant_mean_expression"] = r["mean_expression"]
                g_rows[f"{dataset}_dominant_pct_expressing"] = r["pct_expressing"]
                g_rows[f"{dataset}_dominant_n_samples"] = r["n_samples"]
        g_rows["same_dominant_cell_type"] = g_rows.get("GSE165784_dominant_cell_type") == g_rows.get("GSE245561_dominant_cell_type")
        full_pair = rows[rows["cell_type"] == full_ct]
        g_rows["full_dominant_celltype_detected_in_both_datasets"] = bool(
            (full_pair["pct_expressing"].fillna(0) >= 5).sum() == 2
        )
        g_rows["reproducibility_class"] = (
            "same dominant cell type"
            if g_rows["same_dominant_cell_type"]
            else ("both datasets detect full-object dominant cell type" if g_rows["full_dominant_celltype_detected_in_both_datasets"] else "dataset-divergent/descriptive")
        )
        dominant.append(g_rows)
    reproducibility = pd.DataFrame(dominant)
    reproducibility.to_csv(PROCESSED / "figure2_dataset_reproducibility.csv", index=False)
    reproducibility.to_csv(OUTPUT / "figure2_dataset_reproducibility.csv", index=False)

    colors = pd.DataFrame(
        [{"category": "cell_type", "label": k, "display_label": label_celltype(k), "color": v} for k, v in CELLTYPE_COLORS.items()]
        + [{"category": "dataset", "label": k, "display_label": k, "color": v} for k, v in DATASET_COLORS.items()]
    )
    colors.to_csv(OUTPUT / "figure2_celltype_color_map.csv", index=False)

    return {
        "umap": umap,
        "celltype_counts": celltype_counts,
        "marker_matrix": marker_matrix,
        "candidate_matrix": candidate_matrix,
        "dataset_expression": ds_expr,
        "sample_expression": sample_expr,
        "reproducibility": reproducibility,
    }


def panel_letter(ax: plt.Axes, letter: str) -> None:
    ax.text(-0.08, 1.05, letter, transform=ax.transAxes, ha="left", va="bottom", fontsize=11, fontweight="bold")


def draw_panel_a(ax: plt.Axes, dfs: dict[str, pd.DataFrame]) -> None:
    raw = dfs["raw_qc"].copy()
    filtered = dfs["filtered_qc"]
    filt = filtered[filtered["stage"] == "filtered_pdr_only"][["sample_id", "n_cells"]].rename(columns={"n_cells": "filtered_cells"})
    data = raw.merge(filt, on="sample_id", how="left")
    data["is_pvr_excluded"] = data["disease_state"].astype(str).str.contains("vitreoretinopathy", case=False, na=False)
    data["filtered_cells"] = data["filtered_cells"].fillna(0)
    data = data.sort_values(["is_pvr_excluded", "dataset", "sample_id"], ascending=[True, True, True])
    y = np.arange(len(data))
    colors = [DATASET_COLORS.get(d, "#999999") if not p else DATASET_COLORS["PVR_excluded"] for d, p in zip(data["dataset"], data["is_pvr_excluded"])]
    ax.barh(y + 0.18, data["n_cells"], height=0.32, color="#D8DEE3", edgecolor="none", label="raw cells")
    ax.barh(y - 0.18, data["filtered_cells"], height=0.32, color=colors, edgecolor="white", linewidth=0.4, label="retained PDR cells")
    for yi, pvr in zip(y, data["is_pvr_excluded"]):
        if pvr:
            ax.text(max(data["n_cells"]) * 0.55, yi, "PVR excluded", va="center", fontsize=6.5, color="#666666")
    ax.set_yticks(y)
    ax.set_yticklabels(data["sample_id"], fontsize=6.5)
    ax.invert_yaxis()
    ax.set_xlabel("Cells per sample", fontsize=7)
    ax.set_title("Datasets and retained cells", loc="left", fontsize=8.2, fontweight="bold")
    ax.grid(axis="x", color="#E7ECEF", lw=0.6)
    ax.legend(frameon=True, framealpha=0.86, edgecolor="none", fontsize=5.6, loc="upper right", handlelength=1.1)
    panel_letter(ax, "A")


def draw_umap(
    ax: plt.Axes,
    umap: pd.DataFrame,
    color_col: str,
    colors: dict[str, str],
    title: str,
    letter: str,
    legend_cols: int = 1,
    direct_labels: bool = False,
) -> None:
    rng = np.random.default_rng(7)
    order = rng.permutation(len(umap))
    plot = umap.iloc[order]
    for label, sub in plot.groupby(color_col, sort=False, observed=True):
        ax.scatter(sub["UMAP1"], sub["UMAP2"], s=1.8, c=colors.get(str(label), "#A7A7A7"), label=label_celltype(str(label)) if color_col == "final_cell_type" else str(label), rasterized=True, linewidths=0)
    ax.set_xlabel("UMAP 1", fontsize=7)
    ax.set_ylabel("UMAP 2", fontsize=7)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(title, loc="left", fontsize=8.2, fontweight="bold")
    ax.set_aspect("equal", adjustable="box")
    if direct_labels:
        for label, sub in umap.groupby(color_col, observed=True):
            if len(sub) < 50:
                continue
            ax.text(
                float(sub["UMAP1"].median()),
                float(sub["UMAP2"].median()),
                label_celltype(str(label)).replace("\n", " "),
                fontsize=4.8,
                ha="center",
                va="center",
                color="#222222",
                bbox=dict(fc="white", ec="none", alpha=0.72, boxstyle="round,pad=0.12"),
            )
    else:
        ax.legend(frameon=False, fontsize=5.8, loc="lower left", markerscale=4, ncol=legend_cols, handletextpad=0.2, borderpad=0.2)
    panel_letter(ax, letter)


def draw_dotplot(ax: plt.Axes, matrix: pd.DataFrame, genes: list[str], title: str, letter: str) -> None:
    data = matrix[matrix["gene"].isin(genes)].copy()
    data["gene"] = pd.Categorical(data["gene"], categories=genes[::-1], ordered=True)
    data["cell_type"] = pd.Categorical(data["cell_type"], categories=CELLTYPE_ORDER, ordered=True)
    data = data.sort_values(["gene", "cell_type"])
    x_map = {ct: i for i, ct in enumerate(CELLTYPE_ORDER)}
    y_map = {g: i for i, g in enumerate(genes[::-1])}
    x = data["cell_type"].map(x_map).astype(float)
    y = data["gene"].astype(str).map(y_map).astype(float)
    sizes = np.clip(data["pct_expressing"].fillna(0), 0, 100) * 2.0 + 4
    color_val = data["z_mean_expression_by_gene"].fillna(0).clip(-1.8, 1.8)
    sc = ax.scatter(x, y, s=sizes, c=color_val, cmap="RdBu_r", vmin=-1.8, vmax=1.8, edgecolor="#F8F8F8", linewidth=0.25)
    ax.set_xticks(range(len(CELLTYPE_ORDER)))
    ax.set_xticklabels([label_celltype(ct) for ct in CELLTYPE_ORDER], rotation=45, ha="right", fontsize=6.2)
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes[::-1], fontsize=6.4)
    ax.set_xlim(-0.5, len(CELLTYPE_ORDER) - 0.5)
    ax.set_ylim(-0.7, len(genes) - 0.3)
    ax.grid(color="#E8ECEF", lw=0.45)
    ax.set_axisbelow(True)
    ax.set_title(title, loc="left", fontsize=8.5, fontweight="bold")
    cb = plt.colorbar(sc, ax=ax, fraction=0.025, pad=0.012)
    cb.ax.tick_params(labelsize=5.7, length=2)
    cb.set_label("scaled mean\nexpression", fontsize=5.8)
    panel_letter(ax, letter)


def draw_panel_f(ax: plt.Axes, tables: dict[str, pd.DataFrame], candidate_genes: list[str]) -> None:
    ds_expr = tables["sample_expression"]
    cand = tables["candidate_matrix"]
    dominant = cand.sort_values(["gene", "mean_expression"], ascending=[True, False]).groupby("gene").head(1)
    dominant_ct = dict(zip(dominant["gene"], dominant["cell_type"]))
    rows = []
    for gene in candidate_genes:
        ct = dominant_ct.get(gene)
        if ct is None:
            continue
        sub = ds_expr[(ds_expr["gene"] == gene) & (ds_expr["cell_type"] == ct) & (ds_expr["n_cells"] >= 10)]
        rows.extend([{**r.to_dict(), "dominant_cell_type_full_object": ct} for _, r in sub.iterrows()])
    plot = pd.DataFrame(rows)
    y_map = {g: i for i, g in enumerate(candidate_genes[::-1])}
    offsets = {"GSE165784": 0.13, "GSE245561": -0.13}
    for gene in candidate_genes:
        sub = plot[plot["gene"] == gene]
        if sub.empty:
            continue
        y = y_map[gene]
        for dataset in ["GSE165784", "GSE245561"]:
            rows_dataset = sub[sub["dataset"] == dataset]
            if rows_dataset.empty:
                continue
            jitter = np.linspace(-0.055, 0.055, len(rows_dataset)) if len(rows_dataset) > 1 else np.array([0.0])
            ax.scatter(
                rows_dataset["mean_expression"],
                y + offsets[dataset] + jitter,
                s=12 + rows_dataset["pct_expressing"] * 0.8,
                color=DATASET_COLORS[dataset],
                edgecolor="white",
                linewidth=0.45,
                label=dataset if gene == candidate_genes[0] else None,
                zorder=3,
            )
    ax.set_yticks(range(len(candidate_genes)))
    ax.set_yticklabels(candidate_genes[::-1], fontsize=6.4)
    ax.set_xlabel("Sample-level mean log-normalized expression\nin full-object dominant cell type", fontsize=6.8)
    ax.set_title("Cross-dataset consistency of lesion-context expression", loc="left", fontsize=8.5, fontweight="bold")
    ax.grid(axis="x", color="#E8ECEF", lw=0.5)
    ax.legend(frameon=False, fontsize=6.2, loc="upper right")
    panel_letter(ax, "F")


def save_panel(name: str, drawer, size=(4, 3)) -> None:
    fig, ax = plt.subplots(figsize=size)
    drawer(ax)
    fig.savefig(PANELS / f"{name}.svg", bbox_inches="tight")
    fig.savefig(PANELS / f"{name}.png", bbox_inches="tight", dpi=450)
    plt.close(fig)


def write_manifest() -> None:
    rows = [
        ("A", "raw and retained cells per sample", SOURCES["raw_qc"], "n_cells; disease_state", "all 10 scRNA samples", "raw sample-level counts; PVR flagged", "sample", "01_panel_A_samples.py"),
        ("A", "filtered PDR cells per sample", SOURCES["filtered_qc"], "stage; n_cells", "filtered_pdr_only rows", "sample-level retained counts", "sample", "01_panel_A_samples.py"),
        ("B", "integrated UMAP by cell type", SOURCES["adata"], "obsm['X_umap']; obs['final_cell_type']", "filtered PDR object", "Harmony-derived UMAP visualization only", "cell for visualization", "02_panel_B_celltype_umap.py"),
        ("C", "integrated UMAP by dataset", SOURCES["adata"], "obsm['X_umap']; obs['dataset']", "filtered PDR object", "dataset-colored UMAP visualization", "cell for visualization", "03_panel_C_dataset_structure.py"),
        ("D", "marker dot plot", SOURCES["adata"], "X; obs['final_cell_type']", "canonical genes present in var_names", "dot size=pct expressing; color=gene-scaled mean expression", "cell type descriptive; no inferential test", "04_panel_D_marker_dotplot.py"),
        ("E", "candidate localization dot plot", SOURCES["adata"], "X; obs['final_cell_type']", "top v7 scRNA-supported genes present in var_names", "dot size=pct expressing; color=gene-scaled mean expression", "cell type descriptive; no inferential test", "05_panel_E_candidate_localization.py"),
        ("F", "sample-level cross-dataset consistency", SOURCES["adata"], "X; obs['dataset']; obs['sample_id']; obs['final_cell_type']", "at least 10 cells per sample-cell type", "sample-level mean expression in full-object dominant cell type", "sample descriptive; no inferential test", "06_panel_F_reproducibility.py"),
    ]
    with (DATA / "figure2_source_manifest.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["panel", "plotted_variable", "source_file", "source_column_or_layer", "filtering_rule", "normalization_or_transformation", "statistical_unit", "plotting_script"])
        writer.writerows(rows)


def write_reports(adata: ad.AnnData, dfs: dict[str, pd.DataFrame], tables: dict[str, pd.DataFrame]) -> None:
    raw = dfs["raw_qc"]
    filt = dfs["filtered_qc"]
    raw_pdr = int(raw.loc[raw["disease_state"].eq("Proliferative diabetic retinopathy"), "n_cells"].sum())
    filtered_pdr = int(filt.loc[filt["stage"].eq("filtered_pdr_only"), "n_cells"].sum())
    pvr = raw[raw["disease_state"].astype(str).str.contains("vitreoretinopathy", case=False, na=False)]
    audit = [
        "# Figure 2 scRNA source audit",
        "",
        "## Located source files",
    ]
    for key, path in SOURCES.items():
        audit.append(f"- `{key}`: `{path.relative_to(PROJECT)}`")
    audit.extend(
        [
            "",
            "## Reproduced manuscript numbers",
            f"- Raw PDR cells from raw QC table: {raw_pdr}.",
            f"- Filtered PDR cells from filtered QC table: {filtered_pdr}.",
            f"- AnnData object shape: {adata.n_obs} cells x {adata.n_vars} genes.",
            f"- scRNA samples in raw manifest/QC: {raw['sample_id'].nunique()} total samples.",
            f"- PDR samples retained in final AnnData: {adata.obs['sample_id'].nunique()} samples.",
            f"- Leiden clusters in final AnnData: {adata.obs['leiden_harmony_r0_8'].nunique()}.",
            f"- Preliminary filtered scRNA candidate rows: {len(dfs['scrna_candidates'])}; unique genes: {dfs['scrna_candidates']['gene'].nunique()}.",
            f"- V7 candidate-priority genes with scRNA support: {int((dfs['v7']['n_scrna_clusters'].fillna(0) > 0).sum())}.",
        ]
    )
    if not pvr.empty:
        audit.append(f"- Excluded PVR sample: {pvr['sample_id'].iloc[0]} ({int(pvr['n_cells'].iloc[0])} raw cells).")
    audit.extend(
        [
            "",
            "## Interpretation boundary",
            "The final Figure 2 uses Harmony UMAP coordinates for visualization, marker and candidate dot plots for lesion-context localization, and descriptive sample-level cross-dataset summaries. It does not report PDR differential expression against normal/NPDR controls, and cells are not treated as biological replicates for statistical inference.",
        ]
    )
    (REPORTS / "figure2_scrna_source_audit.md").write_text("\n".join(audit) + "\n")

    ann = dfs["annotation"].copy()
    ann_summary = ann.groupby("final_cell_type")["n_cells"].sum().reindex(CELLTYPE_ORDER).dropna()
    marker_genes = tables["marker_matrix"]["gene"].drop_duplicates().tolist()
    annotation_report = [
        "# Figure 2 annotation audit",
        "",
        "## Final cell-type composition",
    ]
    for ct, n in ann_summary.items():
        annotation_report.append(f"- {label_celltype(ct).replace(chr(10), ' ')}: {int(n)} cells.")
    annotation_report.extend(
        [
            "",
            "## Marker genes used in Panel D",
            "- " + ", ".join(marker_genes),
            "",
            "Markers were selected from predefined canonical marker lists only when present in the AnnData object and detectably expressed in the corresponding annotated cell type. The panel supports annotation plausibility and should not be interpreted as disease differential expression.",
        ]
    )
    (REPORTS / "figure2_annotation_audit.md").write_text("\n".join(annotation_report) + "\n")

    missing = [
        "# Figure 2 missing-data log",
        "",
        "- No normal or NPDR scRNA-seq control object is present; Figure 2 therefore does not use PDR differential-expression language.",
        "- No formal sample-level pseudobulk differential test is reported in Figure 2 because the comparison is cross-dataset consistency in PDR fibrovascular membrane context, not a disease-control contrast.",
        "- Panel F is descriptive and uses sample-level expression summaries with at least 10 cells per sample-cell type; it does not report unstable cell-level P values.",
        "- Proliferative vitreoretinopathy sample GSM5049904 is present in raw QC tables but excluded from the final PDR AnnData object.",
    ]
    (REPORTS / "figure2_missing_data_log.md").write_text("\n".join(missing) + "\n")


def write_legend(adata: ad.AnnData, dfs: dict[str, pd.DataFrame]) -> None:
    raw = dfs["raw_qc"]
    pvr = raw[raw["disease_state"].astype(str).str.contains("vitreoretinopathy", case=False, na=False)]
    pvr_text = f"One PVR sample ({pvr['sample_id'].iloc[0]}) was excluded from the primary PDR object." if not pvr.empty else "No PVR sample was present in the final object."
    legend = f"""# Figure 2. Cell-type-resolved lesion context and cross-dataset consistency in PDR fibrovascular membranes

(A) Public single-cell RNA-seq sample composition for GSE165784 and GSE245561, showing raw cells and quality-control-retained PDR cells at the sample level. {pvr_text} (B) Harmony-integrated UMAP representation of {adata.n_obs:,} retained PDR fibrovascular-membrane cells, colored by final cell-type annotation. The UMAP is used for visualization of the integrated lesion-context landscape. (C) The same UMAP coordinates colored by source dataset, showing dataset contributions after integration. (D) Dot plot of canonical and dataset-supported marker genes across major annotated cell types. Dot size indicates the percentage of cells expressing the gene, and color indicates mean log-normalized expression scaled within each gene. (E) Cell-type localization of prioritized candidate genes selected automatically from the final scRNA-supported candidate-priority table and detected in the AnnData object. Candidate-gene localization indicates expression context and does not imply causal origin. (F) Descriptive sample-level cross-dataset consistency of lesion-context expression. Each point is one sample-cell-type summary with at least 10 cells; no formal inferential test is reported.
"""
    (OUTPUT / "figure2_legend_human_genomics.md").write_text(legend)


def write_readme() -> None:
    (ROOT / "README.md").write_text(
        "# Figure 2 Human Genomics\n\n"
        "Rebuilds the scRNA-seq Figure 2 from `pdr_fvm.final_annotation.h5ad` and project QC/annotation tables.\n\n"
        "Run with the project virtual environment:\n\n"
        "```bash\n.venv/bin/python figure2_human_genomics/scripts/07_assemble_figure2.py\n```\n"
    )


def assemble_figure(adata: ad.AnnData, dfs: dict[str, pd.DataFrame], tables: dict[str, pd.DataFrame]) -> plt.Figure:
    marker_genes = tables["marker_matrix"]["gene"].drop_duplicates().tolist()
    candidate_genes = tables["candidate_matrix"].sort_values("gene_rank_in_v7_available_scRNA")["gene"].drop_duplicates().tolist()
    fig = plt.figure(figsize=(7.25, 10.8))
    gs = fig.add_gridspec(4, 3, height_ratios=[1.0, 1.25, 1.0, 0.95], width_ratios=[1.25, 1.0, 1.0])
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])
    ax_d = fig.add_subplot(gs[1, :])
    ax_e = fig.add_subplot(gs[2, :])
    ax_f = fig.add_subplot(gs[3, :])
    draw_panel_a(ax_a, dfs)
    draw_umap(ax_b, tables["umap"], "final_cell_type", CELLTYPE_COLORS, "Cell-type landscape", "B", direct_labels=True)
    draw_umap(ax_c, tables["umap"], "dataset", DATASET_COLORS, "Dataset structure", "C")
    draw_dotplot(ax_d, tables["marker_matrix"], marker_genes, "Marker support for major lesion-associated cell types", "D")
    draw_dotplot(ax_e, tables["candidate_matrix"], candidate_genes, "Cell-type localization of prioritized candidate genes", "E")
    draw_panel_f(ax_f, tables, candidate_genes)
    fig.suptitle(
        "Figure 2. Cell-type-resolved lesion context and cross-dataset consistency\nin PDR fibrovascular membranes",
        fontsize=8.9,
        fontweight="bold",
        x=0.01,
        ha="left",
        y=0.992,
    )
    fig.subplots_adjust(left=0.08, right=0.96, top=0.915, bottom=0.065, wspace=0.42, hspace=0.9)
    return fig


def save_individual_panels(adata: ad.AnnData, dfs: dict[str, pd.DataFrame], tables: dict[str, pd.DataFrame]) -> None:
    marker_genes = tables["marker_matrix"]["gene"].drop_duplicates().tolist()
    candidate_genes = tables["candidate_matrix"].sort_values("gene_rank_in_v7_available_scRNA")["gene"].drop_duplicates().tolist()
    save_panel("panel_A_samples", lambda ax: draw_panel_a(ax, dfs), (3.7, 2.6))
    save_panel("panel_B_celltype_umap", lambda ax: draw_umap(ax, tables["umap"], "final_cell_type", CELLTYPE_COLORS, "Cell-type landscape", "B", direct_labels=True), (3.6, 2.8))
    save_panel("panel_C_dataset_structure", lambda ax: draw_umap(ax, tables["umap"], "dataset", DATASET_COLORS, "Dataset structure", "C"), (3.6, 2.8))
    save_panel("panel_D_marker_dotplot", lambda ax: draw_dotplot(ax, tables["marker_matrix"], marker_genes, "Marker support for major lesion-associated cell types", "D"), (4.0, 3.3))
    save_panel("panel_E_candidate_localization", lambda ax: draw_dotplot(ax, tables["candidate_matrix"], candidate_genes, "Cell-type localization of prioritized candidate genes", "E"), (4.0, 3.3))
    save_panel("panel_F_reproducibility", lambda ax: draw_panel_f(ax, tables, candidate_genes), (4.0, 3.3))


def main() -> None:
    ensure_dirs()
    adata, dfs = read_sources()
    tables = build_processed_tables(adata, dfs)
    write_manifest()
    write_reports(adata, dfs, tables)
    write_legend(adata, dfs)
    write_readme()
    save_individual_panels(adata, dfs, tables)
    fig = assemble_figure(adata, dfs, tables)
    fig.savefig(OUTPUT / "Figure2_Human_Genomics.svg", bbox_inches="tight")
    fig.savefig(OUTPUT / "Figure2_Human_Genomics.pdf", bbox_inches="tight")
    fig.savefig(OUTPUT / "Figure2_Human_Genomics.png", bbox_inches="tight", dpi=450)
    fig.savefig(OUTPUT / "Figure2_Human_Genomics_600dpi.tiff", bbox_inches="tight", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print(f"Wrote Figure 2 outputs to {OUTPUT}")


if __name__ == "__main__":
    main()
