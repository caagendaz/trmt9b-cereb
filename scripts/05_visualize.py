"""
05_visualize.py
---------------
Step 5: Generate all figures.

Figures produced:
  fig1_trmt9b_expression.pdf    — TRMT9B vs ALKBH8 across 54 GTEx tissues (bar + ratio)
  fig2_tss_distribution.pdf     — TSS distributions by gene group (violin + boxplot)
  fig3_scatter_cereb_tss.pdf    — cerebellum TPM vs TSS for all genes (scatter)
  fig4_purkinje_highlight.pdf   — highlight known Purkinje cell markers in TSS space
  fig5_codon_heatmap.pdf        — codon usage heatmap for top cerebellar genes
"""

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from scipy import stats
import json

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
FIGS = ROOT / "results" / "figures"
FIGS.mkdir(exist_ok=True)

# Color palette — matches our dashboards
COLORS = {
    "Cerebellar-enriched": "#257de0",
    "Housekeeping":        "#00b894",
    "Cerebellar-depleted": "#f47230",
    "Other":               "#c2c2c2",
    "TRMT9B":              "#ec4647",
    "ALKBH8":              "#6a4ce2",
}

PURKINJE_MARKERS = {"CALB1","CALB2","GRID2","GRM1","ITPR1","CBLN1","CBLN3",
                    "PCP2","PCP4","CA8","VSNL1","RORA","SKOR2"}


def fig1_expression(expr_path: Path, ratio_path: Path):
    """TRMT9B vs ALKBH8 expression across tissues."""
    if not expr_path.exists() or not ratio_path.exists():
        print("  Skipping fig1 — step 01 outputs missing")
        return

    expr  = pd.read_csv(expr_path, sep="\t", index_col=0)
    ratio = pd.read_csv(ratio_path, sep="\t", index_col=0)

    if "TRMT9B" not in expr.columns or "ALKBH8" not in expr.columns:
        print("  Skipping fig1 — TRMT9B/ALKBH8 not in expression table")
        return

    # Sort by TRMT9B expression
    order = expr["TRMT9B"].sort_values(ascending=False).index

    fig, axes = plt.subplots(2, 1, figsize=(14, 9), tight_layout=True)
    fig.suptitle("TRMT9B vs ALKBH8 expression across GTEx tissues", fontsize=13, fontweight="bold")

    x = np.arange(len(order))
    w = 0.4

    ax = axes[0]
    ax.bar(x - w/2, expr.loc[order, "TRMT9B"], width=w, color=COLORS["TRMT9B"],
           alpha=0.85, label="TRMT9B")
    ax.bar(x + w/2, expr.loc[order, "ALKBH8"], width=w, color=COLORS["ALKBH8"],
           alpha=0.85, label="ALKBH8")
    ax.set_xticks(x)
    ax.set_xticklabels([t.replace("_"," ") for t in order], rotation=90, fontsize=7)
    ax.set_ylabel("Median TPM (GTEx v10)")
    ax.legend(frameon=False)
    ax.spines[["top","right"]].set_visible(False)
    ax.set_title("Expression levels")

    # Annotate cerebellum
    if "Brain_Cerebellum" in order:
        ci = list(order).index("Brain_Cerebellum")
        ax.annotate("Cerebellum", xy=(ci, expr.loc["Brain_Cerebellum","TRMT9B"]),
                    xytext=(ci+2, expr.loc["Brain_Cerebellum","TRMT9B"]+5),
                    arrowprops=dict(arrowstyle="->", color="black"), fontsize=8)

    ax2 = axes[1]
    ratio_vals = ratio.loc[order, "ratio_TRMT9B_over_ALKBH8"] if "ratio_TRMT9B_over_ALKBH8" in ratio.columns else pd.Series()
    if not ratio_vals.empty:
        colors = ["#ec4647" if v > 1 else "#6a4ce2" for v in ratio_vals]
        ax2.bar(x, ratio_vals, color=colors, alpha=0.8)
        ax2.axhline(1.0, color="black", lw=0.8, ls="--", alpha=0.5)
        ax2.set_xticks(x)
        ax2.set_xticklabels([t.replace("_"," ") for t in order], rotation=90, fontsize=7)
        ax2.set_ylabel("TRMT9B / ALKBH8 ratio")
        ax2.set_title("TRMT9B dominates over ALKBH8 in brain tissues")
        ax2.spines[["top","right"]].set_visible(False)

    fig.savefig(FIGS / "fig1_trmt9b_expression.pdf", bbox_inches="tight")
    fig.savefig(FIGS / "fig1_trmt9b_expression.png", bbox_inches="tight", dpi=150)
    plt.close(fig)
    print("  fig1 saved")


def fig2_tss_distributions(groups_path: Path):
    """TSS violin + box by gene group."""
    if not groups_path.exists():
        print("  Skipping fig2 — step 03 outputs missing")
        return

    df = pd.read_csv(groups_path, sep="\t")
    target = ["Cerebellar-enriched", "Housekeeping", "Cerebellar-depleted"]
    df = df[df["group"].isin(target)].dropna(subset=["tss"])

    fig, ax = plt.subplots(figsize=(8, 6), tight_layout=True)
    palette = {g: COLORS[g] for g in target}

    sns.violinplot(data=df, x="group", y="tss", palette=palette,
                   order=target, inner="box", ax=ax, linewidth=0.8, cut=0)
    ax.set_xlabel("")
    ax.set_ylabel("TRMT9B Sensitivity Score (TSS)\nFraction of codons decoded by wobble-U modified tRNAs")
    ax.set_title("TRMT9B-sensitive codon usage by gene expression group", fontweight="bold")
    ax.spines[["top","right"]].set_visible(False)

    # Add n labels
    for i, grp in enumerate(target):
        n = (df["group"] == grp).sum()
        ax.text(i, ax.get_ylim()[1]*0.97, f"n={n:,}", ha="center", fontsize=8, color="#666666")

    # Add p-value annotation
    pval_path = RESULTS / "03_tss_pvalues.json"
    if pval_path.exists():
        pvals = json.loads(pval_path.read_text())
        key = "Cerebellar-enriched_vs_Housekeeping"
        if key in pvals:
            p = pvals[key]["p_one_sided"]
            sig = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "ns"))
            y_top = df["tss"].max() * 1.05
            ax.plot([0, 1], [y_top, y_top], color="black", lw=1)
            ax.text(0.5, y_top * 1.01, f"{sig} (p={p:.2e})", ha="center", fontsize=9)

    fig.savefig(FIGS / "fig2_tss_distribution.pdf", bbox_inches="tight")
    fig.savefig(FIGS / "fig2_tss_distribution.png", bbox_inches="tight", dpi=150)
    plt.close(fig)
    print("  fig2 saved")


def fig3_scatter(groups_path: Path):
    """Cerebellum TPM vs TSS — all genes."""
    if not groups_path.exists():
        print("  Skipping fig3 — step 03 outputs missing")
        return

    df = pd.read_csv(groups_path, sep="\t").dropna(subset=["tss","cereb_tpm"])
    df = df[df["cereb_tpm"] > 0]

    fig, ax = plt.subplots(figsize=(9, 7), tight_layout=True)

    target = ["Cerebellar-enriched", "Housekeeping", "Cerebellar-depleted", "Other"]
    for grp in target:
        sub = df[df["group"] == grp]
        alpha = 0.6 if grp == "Cerebellar-enriched" else 0.2
        size  = 20  if grp == "Cerebellar-enriched" else 8
        ax.scatter(np.log10(sub["cereb_tpm"] + 0.1), sub["tss"],
                   c=COLORS.get(grp, "#c2c2c2"), alpha=alpha, s=size,
                   label=grp, linewidths=0)

    # Highlight Purkinje markers
    pc = df[df["gene"].isin(PURKINJE_MARKERS)]
    ax.scatter(np.log10(pc["cereb_tpm"] + 0.1), pc["tss"],
               c="gold", edgecolors="black", s=60, linewidths=0.8, zorder=5, label="Purkinje markers")
    for _, row in pc.iterrows():
        ax.annotate(row["gene"],
                    xy=(np.log10(row["cereb_tpm"] + 0.1), row["tss"]),
                    fontsize=7, color="#333333",
                    xytext=(3, 3), textcoords="offset points")

    ax.set_xlabel("Cerebellum expression (log10 TPM)")
    ax.set_ylabel("TRMT9B Sensitivity Score (TSS)")
    ax.set_title("Cerebellar expression vs TRMT9B-sensitive codon usage", fontweight="bold")
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, markerscale=1.5)

    # Correlation for cerebellar-enriched
    sub = df[df["group"] == "Cerebellar-enriched"].dropna()
    if len(sub) > 10:
        r, p = stats.pearsonr(np.log10(sub["cereb_tpm"] + 0.1), sub["tss"])
        ax.text(0.05, 0.95, f"Cerebellar-enriched: r={r:.3f}, p={p:.2e}",
                transform=ax.transAxes, fontsize=8, va="top", color=COLORS["Cerebellar-enriched"])

    fig.savefig(FIGS / "fig3_scatter_cereb_tss.pdf", bbox_inches="tight")
    fig.savefig(FIGS / "fig3_scatter_cereb_tss.png", bbox_inches="tight", dpi=150)
    plt.close(fig)
    print("  fig3 saved")


def fig4_codon_breakdown(groups_path: Path):
    """Per-codon breakdown for top cerebellar genes."""
    if not groups_path.exists():
        print("  Skipping fig4 — step 03 outputs missing")
        return

    df = pd.read_csv(groups_path, sep="\t")
    cereb = df[df["group"] == "Cerebellar-enriched"].sort_values("tss", ascending=False).head(30)
    hk    = df[df["group"] == "Housekeeping"].sort_values("tss", ascending=False).head(30)

    codons = ["n_AGA", "n_GAA", "n_AAA", "n_CAA", "n_GGA"]
    codon_labels = ["AGA (Arg)", "GAA (Glu)", "AAA (Lys)", "CAA (Gln)", "GGA (Gly)"]

    def norm_counts(sub, cols):
        """Normalize to per-100 codons."""
        return sub[cols].div(sub["n_codons"], axis=0) * 100

    cereb_norm = norm_counts(cereb, codons)
    hk_norm    = norm_counts(hk, codons)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True, tight_layout=True)
    fig.suptitle("TRMT9B-sensitive codon frequency per 100 codons", fontweight="bold")

    for ax, data, label, color in [
        (axes[0], cereb_norm, "Cerebellar-enriched (top 30 by TSS)", COLORS["Cerebellar-enriched"]),
        (axes[1], hk_norm,    "Housekeeping (top 30 by TSS)",         COLORS["Housekeeping"]),
    ]:
        means = data.mean()
        sems  = data.sem()
        x = np.arange(len(codons))
        ax.bar(x, means[codons], yerr=sems[codons], color=color, alpha=0.8,
               capsize=4, error_kw={"linewidth": 1.2})
        ax.set_xticks(x)
        ax.set_xticklabels(codon_labels, rotation=20, ha="right")
        ax.set_title(label, fontsize=10)
        ax.spines[["top","right"]].set_visible(False)
        axes[0].set_ylabel("Frequency per 100 codons (mean ± SEM)")

    fig.savefig(FIGS / "fig4_codon_breakdown.pdf", bbox_inches="tight")
    fig.savefig(FIGS / "fig4_codon_breakdown.png", bbox_inches="tight", dpi=150)
    plt.close(fig)
    print("  fig4 saved")


def main():
    print("Generating figures ...")

    fig1_expression(
        RESULTS / "01_trmt9b_alkbh8_expression.tsv",
        RESULTS / "01_trmt9b_alkbh8_ratio.tsv",
    )
    fig2_tss_distributions(RESULTS / "03_gene_groups.tsv")
    fig3_scatter(RESULTS / "03_gene_groups.tsv")
    fig4_codon_breakdown(RESULTS / "03_gene_groups.tsv")

    print(f"\nAll figures saved to {FIGS}/")


if __name__ == "__main__":
    main()
