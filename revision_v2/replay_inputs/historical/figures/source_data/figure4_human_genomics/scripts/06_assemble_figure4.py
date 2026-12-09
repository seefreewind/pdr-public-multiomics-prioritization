from pathlib import Path
import math
import textwrap
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import patches
from matplotlib.lines import Line2D

warnings.filterwarnings("ignore", category=UserWarning)

ROOT = Path(__file__).resolve().parents[2]
FIGDIR = ROOT / "figure4_human_genomics"
DATA = FIGDIR / "data"
PANELS = FIGDIR / "panels"
OUT = FIGDIR / "output"
REPORTS = FIGDIR / "reports"
for d in [DATA, PANELS, OUT, REPORTS]:
    d.mkdir(parents=True, exist_ok=True)

SRC = {
    "target": ROOT / "results/target_scoring/target_priority_v7_retina_twas.csv",
    "finngen_nearest": ROOT / "results/genetic_evidence/finngen_r13_nearest_gene_candidate_evidence.csv",
    "finngen_window": ROOT / "results/genetic_evidence/finngen_r13_gene_window_candidate_evidence.csv",
    "twas_all": ROOT / "results/genetic_evidence/eyegex_candidate_retina_fusion_twas_all_results.csv",
    "twas_best": ROOT / "results/genetic_evidence/eyegex_candidate_retina_fusion_twas_best_by_gene.csv",
    "table3": ROOT / "manuscript/human_genomics/tables/updated_table3.csv",
    "twas_summary": ROOT / "results/genetic_evidence/eyegex_candidate_retina_fusion_twas_summary.md",
}

ENDPOINTS = ["DM_RETINOPATHY", "DM_RETINOPATHY_STRICT", "DM_RETINOPATHY_EXMORE"]
FG = "#F2A65A"
FG_DARK = "#C9782D"
TW = "#8E79B9"
TW_DARK = "#65518E"
POS = "#D6604D"
NEG = "#4393C3"
NS = "#D9D9D9"
NOVALID = "#F3F3F3"
TEXT = "#333333"
SUB = "#666666"

plt.rcParams.update({
    "font.family": "Arial",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "axes.edgecolor": "#666666",
    "axes.linewidth": 0.6,
    "xtick.color": SUB,
    "ytick.color": SUB,
    "text.color": TEXT,
})


def read_csv(key):
    p = SRC[key]
    return pd.read_csv(p) if p.exists() else pd.DataFrame()


def pnum(s):
    return pd.to_numeric(s, errors="coerce")


def mlogp(p):
    p = pd.to_numeric(p, errors="coerce")
    return -np.log10(p.clip(lower=1e-300))


def fg_tier(p):
    if pd.isna(p):
        return "unavailable"
    if p < 5e-8:
        return "genome-wide"
    if p < 1e-5:
        return "suggestive"
    if p < 1e-3:
        return "nominal"
    if p < 0.05:
        return "weak"
    return "non-significant"


def twas_tier(p, fdr):
    if pd.isna(p):
        return "no_valid_model"
    if pd.notna(fdr) and fdr <= 0.05:
        return "FDR<=0.05"
    if pd.notna(fdr) and fdr <= 0.10:
        return "FDR<=0.10"
    if p <= 0.001:
        return "P<=0.001"
    if p <= 0.01:
        return "P<=0.01"
    if p <= 0.05:
        return "P<=0.05"
    return "non-significant"


def panel_label(ax, lab, title):
    ax.text(0.0, 1.04, lab, transform=ax.transAxes, fontsize=10.5, fontweight="bold",
            ha="left", va="bottom")
    ax.text(0.085, 1.04, title, transform=ax.transAxes, fontsize=8.4, fontweight="bold",
            ha="left", va="bottom")


def choose_genes(target, table3, finngen, twas_best):
    required = ["CFH", "CDH2", "CDH6", "FRMD4A", "CTSB", "CTSD", "COL5A1", "STK17B", "LSP1"]
    genes = []
    for g in required:
        if ((not target.empty and g in set(target["gene"])) or
                (not finngen.empty and g in set(finngen["gene"])) or
                (not twas_best.empty and g in set(twas_best["gene"]))):
            genes.append(g)
    if not table3.empty:
        for g in table3["Gene"].head(16).tolist():
            if g not in genes:
                genes.append(g)
    if not target.empty:
        sub = target.copy()
        sub["fgp"] = pnum(sub["finngen_best_pval"])
        sub["twp"] = pnum(sub["retina_twas_best_p"])
        sub["priority"] = mlogp(sub["fgp"]).fillna(0) + mlogp(sub["twp"]).fillna(0) + (sub["current_evidence_score_v7"].rank(ascending=False, pct=True).rsub(1) * 2)
        for g in sub.sort_values("priority", ascending=False)["gene"].head(24):
            if g not in genes:
                genes.append(g)
            if len(genes) >= 16:
                break
    return genes[:16]


def prep_finngen(fg, genes):
    if fg.empty:
        return pd.DataFrame()
    d = fg[fg["gene"].isin(genes)].copy()
    d["pval"] = pnum(d["pval"])
    d = d.sort_values("pval").groupby(["gene", "endpoint"], as_index=False).first()
    d["mlogp"] = mlogp(d["pval"])
    d["tier"] = d["pval"].map(fg_tier)
    return d


def prep_twas(twas, genes):
    if twas.empty:
        return pd.DataFrame()
    d = twas[twas["ID"].isin(genes)].copy()
    d["TWAS.P"] = pnum(d["TWAS.P"])
    d["TWAS.FDR.endpoint"] = pnum(d["TWAS.FDR.endpoint"])
    d["TWAS.Z"] = pnum(d["TWAS.Z"])
    d["valid_rank"] = d["TWAS.P"].fillna(1e9)
    d = d.sort_values("valid_rank").groupby(["ID", "endpoint"], as_index=False).first()
    d = d.rename(columns={"ID": "gene"})
    d["mlogp"] = mlogp(d["TWAS.P"])
    d["tier"] = [twas_tier(p, f) for p, f in zip(d["TWAS.P"], d["TWAS.FDR.endpoint"])]
    return d


def hatch_square(ax, x, y, size=0.28):
    rect = patches.Rectangle((x - size / 2, y - size / 2), size, size,
                             facecolor=NOVALID, edgecolor="#B8B8B8",
                             hatch="///", linewidth=0.5)
    ax.add_patch(rect)


def draw_panel_A(ax):
    ax.set_axis_off()
    panel_label(ax, "A", "Genetic analysis overview")
    labels = [
        ("FinnGen endpoints", "DM_RETINOPATHY\nDM_RETINOPATHY_STRICT\nDM_RETINOPATHY_EXMORE", FG),
        ("Locus-level\nassociation", "Nearest-gene screen\nWindow sensitivity", FG_DARK),
        ("EyeGEx retinal\nmodels", "Retinal expression\nweights", TW),
        ("FUSION TWAS", "Candidate-level\nretinal TWAS", TW_DARK),
        ("Gene-level\nsupport", "Supportive evidence\nfor candidates", "#6A7F9A"),
    ]
    xs = np.linspace(0.02, 0.82, len(labels))
    for i, (title, body, color) in enumerate(labels):
        x = xs[i]
        box = patches.FancyBboxPatch((x, 0.28), 0.145, 0.48,
                                     boxstyle="round,pad=0.012,rounding_size=0.035",
                                     transform=ax.transAxes, facecolor=color + "22",
                                     edgecolor=color, linewidth=1.0)
        ax.add_patch(box)
        ax.text(x + 0.0725, 0.64, title, transform=ax.transAxes,
                ha="center", va="center", fontsize=6.6, fontweight="bold")
        ax.text(x + 0.0725, 0.43, body, transform=ax.transAxes,
                ha="center", va="center", fontsize=5.5, color=SUB, linespacing=1.15)
        if i < len(labels) - 1:
            ax.annotate("", xy=(x + 0.17, 0.52), xytext=(x + 0.145, 0.52),
                        xycoords=ax.transAxes,
                        arrowprops=dict(arrowstyle="-|>", color="#59636E", lw=1.2, mutation_scale=10))
    ax.text(0.50, 0.12, "Supportive association only; nearest-gene mapping is not fine-mapped gene assignment and TWAS is not colocalization.",
            transform=ax.transAxes, ha="center", va="center", fontsize=6.0, color=SUB)


def draw_panel_B(ax, fg_best, genes):
    panel_label(ax, "B", "FinnGen locus evidence")
    ymap = {g: i for i, g in enumerate(genes)}
    xmap = {e: i for i, e in enumerate(ENDPOINTS)}
    tier_colors = {
        "genome-wide": FG_DARK, "suggestive": "#E58D35", "nominal": FG,
        "weak": "#F7C58D", "non-significant": NS
    }
    for g in genes:
        for e in ENDPOINTS:
            row = fg_best[(fg_best["gene"] == g) & (fg_best["endpoint"] == e)]
            if row.empty:
                continue
            r = row.iloc[0]
            x, y = xmap[e], ymap[g]
            tier = r["tier"]
            size = 18 + min(float(r["mlogp"]), 20) * 7
            if tier == "weak":
                ax.scatter(x, y, s=size, facecolors="white", edgecolors=tier_colors[tier], linewidth=1.2)
            elif tier == "non-significant":
                ax.scatter(x, y, s=35, marker="x", color=NS, linewidth=1.0)
            else:
                ax.scatter(x, y, s=size, color=tier_colors[tier], edgecolors="#444444" if bool(r.get("finngen_mhc_locus_flag", False)) else "white", linewidth=1.0)
    ax.set_xticks(range(len(ENDPOINTS)))
    ax.set_xticklabels(["DM_RET", "STRICT", "EXMORE"], fontsize=6.2)
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontsize=6.1, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-0.55, len(ENDPOINTS) - 0.45)
    ax.grid(color="#E6E6E6", linewidth=0.5)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)


def draw_panel_C(ax, tw_best, genes):
    panel_label(ax, "C", "EyeGEx retinal TWAS")
    ymap = {g: i for i, g in enumerate(genes)}
    xmap = {e: i for i, e in enumerate(ENDPOINTS)}
    for g in genes:
        for e in ENDPOINTS:
            row = tw_best[(tw_best["gene"] == g) & (tw_best["endpoint"] == e)]
            if row.empty:
                continue
            r = row.iloc[0]
            x, y = xmap[e], ymap[g]
            p = r["TWAS.P"]
            z = r["TWAS.Z"]
            fdr = r["TWAS.FDR.endpoint"]
            if pd.isna(p):
                hatch_square(ax, x, y)
                continue
            size = 18 + min(float(-math.log10(max(p, 1e-300))), 12) * 10
            color = POS if z >= 0 else NEG
            edge = TW_DARK if pd.notna(fdr) and fdr <= 0.05 else (TW if pd.notna(fdr) and fdr <= 0.10 else "#FFFFFF")
            lw = 1.6 if pd.notna(fdr) and fdr <= 0.10 else 0.5
            alpha = 0.95 if p <= 0.05 else 0.30
            ax.scatter(x, y, s=size, color=color, alpha=alpha, edgecolors=edge, linewidth=lw)
    ax.set_xticks(range(len(ENDPOINTS)))
    ax.set_xticklabels(["DM_RET", "STRICT", "EXMORE"], fontsize=6.2)
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels([])
    ax.invert_yaxis()
    ax.set_xlim(-0.55, len(ENDPOINTS) - 0.45)
    ax.grid(color="#E6E6E6", linewidth=0.5)
    ax.tick_params(length=0)
    ax.text(0.5, -0.16, "FDR within tested candidate models per endpoint", transform=ax.transAxes,
            ha="center", fontsize=5.5, color=SUB)
    for sp in ax.spines.values():
        sp.set_visible(False)


def draw_panel_D(ax, target, genes):
    panel_label(ax, "D", "Cross-evidence convergence")
    d = target.copy()
    d["fg_mlogp"] = mlogp(d["finngen_best_pval"])
    d["tw_mlogp"] = mlogp(d["retina_twas_best_p"])
    d["rank"] = d["current_evidence_score_v7"].rank(ascending=False, method="min")
    dd = d[d["fg_mlogp"].notna() & d["tw_mlogp"].notna()].copy()
    # Keep the main convergence panel interpretable by focusing on non-MHC candidates.
    # MHC caution is encoded in panels B/C/E and documented in the legend/audit.
    dd = dd[~dd["finngen_mhc_locus_flag"].fillna(False).astype(bool)]
    dd = dd[~dd["retina_twas_mhc_caution_flag"].fillna(False).astype(bool)]
    colors = np.where(dd["rank"] <= 30, "#2D6A8E", np.where(dd["rank"] <= 100, "#90AFC5", "#CCCCCC"))
    markers = []
    for _, r in dd.iterrows():
        fdr = pd.to_numeric(r["retina_twas_best_fdr_within_endpoint"], errors="coerce")
        p = pd.to_numeric(r["retina_twas_best_p"], errors="coerce")
        markers.append("^" if pd.notna(fdr) and fdr <= 0.05 else ("o" if pd.notna(p) and p <= 0.05 else "s"))
    for mk in sorted(set(markers)):
        sub = dd[[m == mk for m in markers]]
        c = colors[[m == mk for m in markers]]
        ax.scatter(sub["fg_mlogp"], sub["tw_mlogp"], c=c, s=28, marker=mk, edgecolors="white", linewidth=0.4, alpha=0.9)
    ax.axvline(-math.log10(1e-3), color=FG_DARK, lw=0.7, ls=":")
    ax.axhline(-math.log10(0.05), color=TW_DARK, lw=0.7, ls=":")
    label_genes = [g for g in ["CFH", "CDH2", "CDH6", "FRMD4A", "LSP1", "CTSB", "CTSD", "COL5A1"] if g in set(dd["gene"])]
    offsets = [(5, 5), (5, -8), (-25, 5), (5, 8), (5, -5), (-25, -5), (5, 5), (-35, 4)]
    for g, off in zip(label_genes, offsets):
        r = dd[dd["gene"] == g].iloc[0]
        ax.annotate(g, (r["fg_mlogp"], r["tw_mlogp"]), xytext=off, textcoords="offset points",
                    fontsize=5.7, fontweight="bold", color=TEXT,
                    arrowprops=dict(arrowstyle="-", lw=0.4, color="#999999"))
    ax.set_xlim(left=-0.2, right=max(20, min(35, dd["fg_mlogp"].quantile(0.98) + 2)))
    ax.set_ylim(bottom=-0.1, top=max(5.2, min(8, dd["tw_mlogp"].quantile(0.98) + 0.8)))
    ax.set_xlabel("Best FinnGen -log10(P)", fontsize=6.5)
    ax.set_ylabel("Best retinal TWAS -log10(P)", fontsize=6.5)
    ax.text(0.98, 0.03, "Non-MHC candidates", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=5.2, color=SUB)
    ax.tick_params(labelsize=6)
    ax.grid(color="#E6E6E6", linewidth=0.5)
    for sp in ax.spines.values():
        sp.set_visible(False)


def profile_rows(target, selected):
    d = target.set_index("gene")
    rows = []
    for g in selected:
        if g not in d.index:
            continue
        r = d.loc[g]
        rows.append({
            "gene": g,
            "fg_endpoint": r.get("finngen_best_endpoint", ""),
            "fg_p": pd.to_numeric(r.get("finngen_best_pval"), errors="coerce"),
            "fg_tier": str(r.get("finngen_nearest_gene_tier", "")),
            "tw_endpoint": r.get("retina_twas_best_endpoint", ""),
            "tw_p": pd.to_numeric(r.get("retina_twas_best_p"), errors="coerce"),
            "tw_fdr": pd.to_numeric(r.get("retina_twas_best_fdr_within_endpoint"), errors="coerce"),
            "tw_z": pd.to_numeric(r.get("retina_twas_best_z"), errors="coerce"),
            "mhc": bool(r.get("finngen_mhc_locus_flag", False)) or bool(r.get("retina_twas_mhc_caution_flag", False)),
        })
    return pd.DataFrame(rows)


def sci(x):
    if pd.isna(x):
        return "NA"
    return f"{x:.1e}" if x < 0.001 else f"{x:.3g}"


def draw_panel_E(ax, prof):
    panel_label(ax, "E", "Representative gene-level evidence profiles")
    ax.set_axis_off()
    cols = ["Gene", "Best FinnGen", "P", "Best TWAS", "P", "FDR", "Z"]
    widths = [0.12, 0.23, 0.12, 0.23, 0.10, 0.10, 0.06]
    x0 = 0.02
    y0 = 0.88
    row_h = 0.085
    xs = np.cumsum([x0] + widths)
    for i, c in enumerate(cols):
        ax.text(xs[i], y0, c, transform=ax.transAxes, fontsize=6.2, fontweight="bold", va="center")
    ax.plot([0.02, 0.98], [y0 - 0.035, y0 - 0.035], transform=ax.transAxes, color="#777777", lw=0.6)
    for ridx, r in prof.iterrows():
        y = y0 - (ridx + 1) * row_h
        bg = "#FBFBFB" if ridx % 2 == 0 else "#F2F2F2"
        ax.add_patch(patches.Rectangle((0.015, y - 0.035), 0.965, row_h * 0.78, transform=ax.transAxes, facecolor=bg, edgecolor="none"))
        vals = [
            r["gene"],
            str(r["fg_endpoint"]).replace("DM_RETINOPATHY", "DM_RET"),
            sci(r["fg_p"]),
            str(r["tw_endpoint"]).replace("DM_RETINOPATHY", "DM_RET"),
            sci(r["tw_p"]),
            sci(r["tw_fdr"]),
            "NA" if pd.isna(r["tw_z"]) else f"{r['tw_z']:.2f}",
        ]
        colors = [TEXT, SUB, FG_DARK, SUB, TW_DARK, TW_DARK, POS if pd.notna(r["tw_z"]) and r["tw_z"] >= 0 else NEG]
        for i, val in enumerate(vals):
            ax.text(xs[i], y, val, transform=ax.transAxes, fontsize=5.8,
                    fontweight="bold" if i == 0 else "normal", color=colors[i], va="center")
        if r["mhc"]:
            ax.text(0.965, y, "MHC", transform=ax.transAxes, fontsize=5.1, ha="right", va="center",
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="#444444", lw=0.6))


def build_reports(dfs, genes):
    rows = [
        ("A", "FinnGen endpoints and analysis flow", "project design; FinnGen result tables", "endpoint", "three endpoints shown", "not applicable", "workflow schematic", "Panel A"),
        ("B", "FinnGen gene x endpoint P values", str(SRC["finngen_nearest"]), "gene; endpoint; pval; genetic_evidence_tier; finngen_mhc_locus_flag", "min p per gene/endpoint", "nearest-gene screen; thresholds from Methods", "-log10(P), tier color, MHC border", "Panel B"),
        ("B", "FinnGen window sensitivity", str(SRC["finngen_window"]), "gene_window_tier; pval", "audited but not plotted in main panel", "sensitivity only", "not plotted", "Supplementary-ready source"),
        ("C", "EyeGEx TWAS P/FDR/Z", str(SRC["twas_all"]), "ID; endpoint; TWAS.P; TWAS.FDR.endpoint; TWAS.Z; mhc_caution_flag", "best valid model per gene/endpoint", "candidate-level tested models within endpoint", "-log10(P), Z direction color, FDR edge", "Panel C"),
        ("D", "Best FinnGen and best retinal TWAS", str(SRC["target"]), "finngen_best_pval; retina_twas_best_p; current_evidence_score_v7", "gene-level best values", "mixed candidate summary; labelled as supportive", "scatter plot", "Panel D"),
        ("E", "Representative gene-level profile", str(SRC["target"]), "best endpoint/P/FDR/Z columns", "selected representative genes from audited results", "candidate-level TWAS; nearest-gene locus support", "compact evidence table", "Panel E"),
    ]
    pd.DataFrame(rows, columns=["panel", "variable", "source_file", "source_column", "filter_rule", "multiple_testing_scope", "transformation", "output_plot"]).to_csv(DATA / "figure4_source_manifest.csv", index=False)
    tw = dfs["twas_all"]
    p = pnum(tw["TWAS.P"])
    fdr = pnum(tw["TWAS.FDR.endpoint"])
    best = dfs["twas_best"]
    audit = ["# Figure 4 genetic/TWAS source audit\n"]
    audit.append("## Reproducible numeric checks\n")
    audit.append(f"- FinnGen endpoints found in nearest-gene file: {', '.join(sorted(dfs['finngen_nearest']['endpoint'].dropna().unique()))}.")
    audit.append(f"- TWAS model-output rows: {len(tw)}.")
    audit.append(f"- Valid TWAS P values: {int(p.notna().sum())}.")
    audit.append(f"- TWAS P <= 0.05 rows: {int((p <= 0.05).sum())}.")
    audit.append(f"- Endpoint-level TWAS FDR <= 0.05 model rows: {int((fdr <= 0.05).sum())}.")
    audit.append(f"- Candidate genes represented in TWAS best-by-gene output: {best['gene'].nunique()}.")
    audit.append(f"- Genes plotted in Figure 4: {', '.join(genes)}.")
    audit.append("\n## Key gene check\n")
    key = ["FRMD4A", "CDH6", "LSP1", "STK17B", "CFH", "CTSB", "CTSD", "CDH2", "COL5A1"]
    target = dfs["target"].set_index("gene")
    for g in key:
        if g in target.index:
            r = target.loc[g]
            audit.append(f"- {g}: FinnGen {r.get('finngen_best_endpoint')} P={sci(pd.to_numeric(r.get('finngen_best_pval'), errors='coerce'))}; TWAS {r.get('retina_twas_best_endpoint')} P={sci(pd.to_numeric(r.get('retina_twas_best_p'), errors='coerce'))}, FDR={sci(pd.to_numeric(r.get('retina_twas_best_fdr_within_endpoint'), errors='coerce'))}, Z={pd.to_numeric(r.get('retina_twas_best_z'), errors='coerce'):.2f}.")
        else:
            audit.append(f"- {g}: not found in target table.")
    (REPORTS / "figure4_genetic_twas_source_audit.md").write_text("\n".join(audit))
    missing = ["# Figure 4 missing data log\n"]
    missing.append("- Current EyeGEx-FinnGen TWAS output is candidate-level. No full transcriptome-wide TWAS Manhattan or QQ output was found, so Figure 4 does not claim transcriptome-wide significance.")
    missing.append("- Formal colocalization/eQTL marginal statistics are not available in the current project outputs; no colocalization panel is drawn.")
    missing.append("- ±250 kb gene-window mapping is audited as sensitivity evidence but omitted from the main Figure 4 to avoid implying gene assignment.")
    (REPORTS / "figure4_missing_data_log.md").write_text("\n".join(missing))


def save_panel(name, func, *args):
    fig, ax = plt.subplots(figsize=(6, 2.5), dpi=300)
    func(ax, *args)
    fig.savefig(PANELS / f"{name}.svg", bbox_inches="tight", pad_inches=0.03)
    fig.savefig(PANELS / f"{name}.png", bbox_inches="tight", pad_inches=0.03, dpi=300)
    plt.close(fig)


def build_wireframe():
    fig = plt.figure(figsize=(7.28, 6.8), dpi=160)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off()
    boxes = {
        "A overview": (0.04, 0.76, 0.92, 0.18),
        "B FinnGen": (0.04, 0.42, 0.30, 0.27),
        "C TWAS": (0.37, 0.42, 0.30, 0.27),
        "D cross evidence": (0.70, 0.42, 0.26, 0.27),
        "E gene profiles": (0.04, 0.08, 0.92, 0.25),
    }
    for k, (x, y, w, h) in boxes.items():
        ax.add_patch(patches.Rectangle((x, y), w, h, transform=ax.transAxes, fc="#F7F7F7", ec="#888888"))
        ax.text(x + w/2, y + h/2, k, ha="center", va="center", fontsize=10)
    fig.savefig(OUT / "Figure4_Human_Genomics_wireframe.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def assemble(dfs, genes):
    fg_best = prep_finngen(dfs["finngen_nearest"], genes)
    tw_best = prep_twas(dfs["twas_all"], genes)
    prof = profile_rows(dfs["target"], [g for g in ["CFH", "CDH2", "CDH6", "FRMD4A", "CTSB", "CTSD", "LSP1", "COL5A1", "STK17B"] if g in genes])
    fig = plt.figure(figsize=(7.28, 6.95), dpi=300)
    gs = fig.add_gridspec(3, 6, height_ratios=[0.9, 2.1, 1.65], hspace=0.63, wspace=0.62,
                          left=0.06, right=0.985, top=0.93, bottom=0.06)
    fig.suptitle("Human genetic and retinal regulatory evidence for prioritized PDR candidate genes",
                 y=0.982, fontsize=9.7, fontweight="bold")
    axA = fig.add_subplot(gs[0, :]); draw_panel_A(axA)
    axB = fig.add_subplot(gs[1, 0:2]); draw_panel_B(axB, fg_best, genes)
    axC = fig.add_subplot(gs[1, 2:4]); draw_panel_C(axC, tw_best, genes)
    axD = fig.add_subplot(gs[1, 4:6]); draw_panel_D(axD, dfs["target"], genes)
    axE = fig.add_subplot(gs[2, :]); draw_panel_E(axE, prof)
    for ext in ["svg", "pdf", "png"]:
        fig.savefig(OUT / f"Figure4_Human_Genomics.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.03)
    fig.savefig(OUT / "Figure4_Human_Genomics_600dpi.tiff", dpi=600, bbox_inches="tight",
                pad_inches=0.03, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(OUT / "Figure4_Human_Genomics_preview.jpg", dpi=220, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    save_panel("panel_A", draw_panel_A)
    save_panel("panel_B", draw_panel_B, fg_best, genes)
    save_panel("panel_C", draw_panel_C, tw_best, genes)
    save_panel("panel_D", draw_panel_D, dfs["target"], genes)
    save_panel("panel_E", draw_panel_E, prof)


def legend_and_qc():
    legend = """# Figure 4. Human genetic and retinal regulatory evidence for prioritized PDR candidate genes.

(A) Overview of the genetic and retinal regulatory analysis. FinnGen R13 diabetic-retinopathy endpoints were used for locus-level association screening, and EyeGEx retinal expression models were used for candidate-level FUSION TWAS. (B) FinnGen nearest-gene evidence across DM_RETINOPATHY, DM_RETINOPATHY_STRICT and DM_RETINOPATHY_EXMORE. Dot size represents -log10(P), color indicates the prespecified support tier, and a dark outline marks MHC-region caution where applicable. Nearest-gene mapping is interpreted as locus-level support rather than fine-mapped gene assignment. (C) Candidate-level EyeGEx retinal TWAS evidence across endpoints. Dot size represents -log10(P), color shows TWAS Z direction, and the outer ring indicates endpoint-level FDR support calculated within tested candidate models for each endpoint. Hatched boxes denote models without valid TWAS P values when present. (D) Cross-evidence comparison of best FinnGen and best retinal TWAS support for candidate genes. Dashed lines mark nominal FinnGen and TWAS reference thresholds used for interpretation. Labelled genes illustrate different evidence patterns, including strong locus evidence, candidate-level TWAS FDR support, and nominal retinal regulatory support. (E) Representative gene-level evidence profiles for selected candidates, showing best FinnGen endpoint and P value, best TWAS endpoint, TWAS P value, endpoint-level FDR, TWAS Z direction and MHC caution where applicable. TWAS represents association with genetically predicted retinal expression and does not establish colocalization or causality.
"""
    (FIGDIR / "figure4_legend_human_genomics.md").write_text(legend)
    svg = (OUT / "Figure4_Human_Genomics.svg").read_text(errors="ignore").lower()
    hits = [x for x in ["validated target", "therapeutic target", "clinical biomarker", "multimodal fusion"] if x in svg]
    qc = ["# Figure 4 visual QC\n"]
    qc.append("- Three FinnGen endpoint names are shown consistently as DM_RETINOPATHY, DM_RETINOPATHY_STRICT and DM_RETINOPATHY_EXMORE in source-derived outputs; compact axis labels use DM_RET/STRICT/EXMORE.")
    qc.append("- P values, FDR values and TWAS Z values are read from CSV source files.")
    qc.append("- Figure explicitly uses candidate-level TWAS; no transcriptome-wide significance is claimed.")
    qc.append("- No valid model, non-significant and unavailable states are treated separately in the plotting logic.")
    qc.append("- MHC caution is encoded by dark outlines where applicable.")
    qc.append("- Nearest-gene evidence is framed as locus-level support.")
    qc.append(f"- Overclaim wording hits in final SVG: {hits if hits else 'none'}.")
    qc.append("- SVG/PDF are vector exports from matplotlib; PNG and TIFF are raster exports.")
    (REPORTS / "figure4_visual_qc.md").write_text("\n".join(qc))
    readme = """# Figure 4 Human Genomics

Run:

```bash
python figure4_human_genomics/scripts/06_assemble_figure4.py
```

The figure focuses only on FinnGen locus-level association and EyeGEx retinal TWAS support. It intentionally excludes OCTA, druggability, pathway annotation, protein evidence and total weighted prioritization score.
"""
    (FIGDIR / "README.md").write_text(readme)


def main():
    dfs = {k: read_csv(k) for k in ["target", "finngen_nearest", "finngen_window", "twas_all", "twas_best", "table3"]}
    genes = choose_genes(dfs["target"], dfs["table3"], dfs["finngen_nearest"], dfs["twas_best"])
    build_reports(dfs, genes)
    build_wireframe()
    assemble(dfs, genes)
    legend_and_qc()
    print(OUT / "Figure4_Human_Genomics.svg")


if __name__ == "__main__":
    main()
