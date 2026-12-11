"""
03_cerebellum_genes.py
----------------------
Step 3: Core statistical test.

Split genes into:
  - Cerebellar-enriched  : cerebellum TPM ≥ 5× median across all tissues
  - Housekeeping         : expressed (TPM ≥ 1) in ≥ 90% of tissues, CV < 0.5
  - Cerebellar-depleted  : lowest expression in cerebellum

For each group, compare TRMT9B Sensitivity Scores (TSS).

Hypothesis: If TRMT9B-dependent codons are specifically needed for cerebellar
translation, cerebellar-enriched genes should have significantly higher TSS
than housekeeping genes.

Outputs:
  results/03_gene_groups.tsv       — gene group assignments + TSS
  results/03_tss_comparison.tsv    — group-level statistics
  results/03_tss_pvalues.json      — Mann-Whitney U p-values
"""

import json
from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"

FOLD_THRESHOLD = 5.0   # cerebellum must be this many times median to be "enriched"
HK_CV_MAX     = 0.5    # housekeeping genes have low cross-tissue CV
HK_DETECTED   = 0.90   # fraction of tissues where TPM >= 1 for housekeeping


def load_gtex_full(results_dir: Path) -> tuple[pd.DataFrame, str]:
    """Load GTEx from already-parsed data or re-parse."""
    # We stored the expression table in step 01
    expr_path = results_dir / "01_trmt9b_alkbh8_expression.tsv"
    if expr_path.exists():
        # That file has the genes-of-interest only — re-parse full GTEx
        pass

    import gzip
    gtex_path = ROOT / "data" / "gtex_v10_median_tpm.gct.gz"
    print(f"Loading GTEx ...", end=" ", flush=True)
    with gzip.open(gtex_path) as f:
        lines = f.read().decode().split("\n")
    header = lines[2].split("\t")
    tissues = header[2:]
    rows = {}
    for line in lines[3:]:
        if not line.strip():
            continue
        parts = line.split("\t")
        gene_name = parts[1]
        vals = [float(x) for x in parts[2:] if x]
        if len(vals) == len(tissues):
            rows[gene_name] = dict(zip(tissues, vals))
    df = pd.DataFrame(rows).T
    print(f"{df.shape}")

    cereb_col = "Brain_Cerebellum"
    if cereb_col not in df.columns:
        cereb_col = [c for c in df.columns if "Cerebellum" in c][0]
    return df, cereb_col


def classify_genes(df: pd.DataFrame, cereb_col: str) -> pd.DataFrame:
    """Assign each gene to a group."""
    n_tissues = df.shape[1]
    median_tpm = df.median(axis=1)
    cereb_tpm  = df[cereb_col]
    cv         = df.std(axis=1) / (df.mean(axis=1) + 1e-6)
    detected   = (df >= 1.0).sum(axis=1) / n_tissues

    fold = cereb_tpm / (median_tpm + 0.1)

    groups = []
    for gene in df.index:
        f   = fold[gene]
        c   = cv[gene]
        det = detected[gene]
        tpm = cereb_tpm[gene]

        if f >= FOLD_THRESHOLD and tpm >= 5.0:
            grp = "Cerebellar-enriched"
        elif det >= HK_CV_MAX and c < HK_CV_MAX and tpm >= 1.0:
            grp = "Housekeeping"
        elif cereb_tpm[gene] < 1.0 and detected[gene] >= 0.5:
            grp = "Cerebellar-depleted"
        else:
            grp = "Other"

        groups.append({
            "gene": gene,
            "group": grp,
            "cereb_tpm": round(cereb_tpm[gene], 2),
            "median_tpm": round(median_tpm[gene], 2),
            "cereb_fold": round(f, 2),
            "cv": round(c, 3),
            "frac_detected": round(det, 3),
        })

    gdf = pd.DataFrame(groups)
    counts = gdf["group"].value_counts()
    print("Gene group counts:")
    print(counts.to_string())
    return gdf


def main():
    # Load codon scores from step 02
    codon_path = RESULTS / "02_codon_scores.tsv"
    if not codon_path.exists():
        raise FileNotFoundError("Run 02_codon_index.py first")
    codon_df = pd.read_csv(codon_path, sep="\t").set_index("gene")
    print(f"Codon scores loaded: {len(codon_df)} genes")

    # Load GTEx
    gtex_df, cereb_col = load_gtex_full(RESULTS)
    print(f"Using cerebellum column: {cereb_col}")

    # Classify genes
    groups = classify_genes(gtex_df, cereb_col)

    # Merge with codon scores
    merged = groups.merge(
        codon_df[["tss", "tss_strict", "max_sensitive_run", "n_runs_3plus",
                  "n_codons", "n_AGA", "n_GAA", "n_AAA", "n_CAA", "n_GGA"]],
        left_on="gene", right_index=True, how="inner"
    )
    merged.to_csv(RESULTS / "03_gene_groups.tsv", sep="\t", index=False)
    print(f"\nMerged gene groups + codon scores: {len(merged)}")

    # ── Statistical comparison
    target_groups = ["Cerebellar-enriched", "Housekeeping", "Cerebellar-depleted"]
    group_stats = []
    group_data  = {}

    for grp in target_groups:
        sub = merged[merged["group"] == grp]["tss"].dropna()
        group_data[grp] = sub.values
        group_stats.append({
            "group": grp,
            "n": len(sub),
            "mean_tss": round(sub.mean(), 4),
            "median_tss": round(sub.median(), 4),
            "std_tss": round(sub.std(), 4),
            "q25_tss": round(sub.quantile(0.25), 4),
            "q75_tss": round(sub.quantile(0.75), 4),
        })

    stats_df = pd.DataFrame(group_stats)
    stats_df.to_csv(RESULTS / "03_tss_comparison.tsv", sep="\t", index=False)
    print("\nGroup TSS statistics:")
    print(stats_df.to_string(index=False))

    # ── Mann-Whitney U tests
    pvalues = {}
    comparisons = [
        ("Cerebellar-enriched", "Housekeeping"),
        ("Cerebellar-enriched", "Cerebellar-depleted"),
        ("Housekeeping", "Cerebellar-depleted"),
    ]
    print("\nMann-Whitney U tests (one-sided: cerebellar > other):")
    for a, b in comparisons:
        if a in group_data and b in group_data and len(group_data[a]) > 0 and len(group_data[b]) > 0:
            stat, p = stats.mannwhitneyu(group_data[a], group_data[b], alternative="greater")
            key = f"{a}_vs_{b}"
            pvalues[key] = {
                "U": float(stat),
                "p_one_sided": float(p),
                "significant_alpha_0.05": bool(p < 0.05),
            }
            sig = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "ns"))
            print(f"  {a} vs {b}: U={stat:.0f}, p={p:.2e} {sig}")

    (RESULTS / "03_tss_pvalues.json").write_text(json.dumps(pvalues, indent=2))

    # ── Top cerebellar genes by TSS
    cereb_top = merged[merged["group"] == "Cerebellar-enriched"].sort_values("tss", ascending=False)
    print(f"\nTop 20 cerebellar-enriched genes by TSS:")
    print(cereb_top[["gene","cereb_tpm","cereb_fold","tss","tss_strict","max_sensitive_run"]]
          .head(20).to_string(index=False))

    # ── Known Purkinje cell markers
    purkinje_markers = ["CALB1","CALB2","GRID2","GRM1","ITPR1","CBLN1","CBLN3",
                        "PCP2","PCP4","CA8","VSNL1","RORA","SKOR2","ZEB2"]
    found = merged[merged["gene"].isin(purkinje_markers)]
    if len(found):
        print(f"\nKnown Purkinje cell markers in dataset ({len(found)}):")
        print(found[["gene","group","cereb_tpm","tss","tss_strict"]].to_string(index=False))

    print("\nDone. See results/03_*")


if __name__ == "__main__":
    main()
