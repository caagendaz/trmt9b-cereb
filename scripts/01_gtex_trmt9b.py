"""
01_gtex_trmt9b.py
-----------------
Step 1: Profile TRMT9B vs ALKBH8 expression across all GTEx v10 tissues.

Outputs:
  results/01_trmt9b_alkbh8_expression.tsv  — per-tissue TPM for both genes
  results/01_trmt9b_alkbh8_ratio.tsv       — TRMT9B/ALKBH8 ratio per tissue
  results/01_cerebellum_enriched_genes.tsv — genes with cerebellum TPM >= 5x median
"""

import gzip, io, json, sys
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

# ── TRMT9B-sensitive codons (wobble-U, Trm9/ALKBH8/TRMT9B substrate family)
# Source: Lentini et al. 2018, Hogan et al. 2023, Deng et al. 2015
# tRNA substrates: tRNAArg(UCU), tRNAGly(UCC), tRNALys(UUU), tRNAGln(UUG), tRNAGlu(UUC)
# Cognate codons (NNA / NNG read by wobble-U modified tRNAs):
TRMT9B_SENSITIVE_CODONS = {
    "AGA",  # Arg  — read by tRNAArg(UCU) with mcm5U
    "AGG",  # Arg  — partial wobble reading
    "GAA",  # Glu  — read by tRNAGlu(UUC) with mcm5U
    "GAG",  # Glu  — read by tRNAGlu(UUC) wobble
    "AAA",  # Lys  — read by tRNALys(UUU) with mcm5U/mcm5s2U
    "AAG",  # Lys  — read by tRNALys(UUU) wobble
    "CAA",  # Gln  — read by tRNAGln(UUG) with mcm5U
    "CAG",  # Gln  — read by tRNAGln(UUG) wobble
    "GGA",  # Gly  — read by tRNAGly(UCC) with mcm5U
    "GGG",  # Gly  — read by tRNAGly(UCC) wobble
}

GENES_OF_INTEREST = [
    "TRMT9B", "ALKBH8",        # the two Trm9 paralogs
    "ELP1", "ELP2", "ELP3", "ELP4", "ELP5", "ELP6",  # Elongator (upstream)
    "CTU1", "CTU2",             # thiolation (downstream)
    "NSUN2", "TRMT5",           # other methyltransferases for comparison
]


def load_gtex(path: Path) -> pd.DataFrame:
    """Parse GTEx GCT format → DataFrame (gene_name x tissue)."""
    print(f"Loading GTEx from {path.name} ...", end=" ", flush=True)
    with gzip.open(path) as f:
        lines = f.read().decode().split("\n")
    # Line 0: #1.2  Line 1: nrow ncol  Line 2: header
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
    print(f"{df.shape[0]} genes × {df.shape[1]} tissues")
    return df


def cerebellum_enrichment(df: pd.DataFrame, cereb_col: str, fold: float = 5.0) -> pd.Series:
    """Return genes with cerebellum TPM >= fold × median across all tissues."""
    median_expr = df.median(axis=1)
    cereb_expr  = df[cereb_col]
    ratio = cereb_expr / median_expr.replace(0, np.nan)
    return ratio


def main():
    gtex_path = DATA / "gtex_v10_median_tpm.gct.gz"
    if not gtex_path.exists():
        sys.exit(f"GTEx file not found: {gtex_path}\nRun: bash scripts/download.sh")

    df = load_gtex(gtex_path)

    # ── Find cerebellum columns
    cereb_cols = [c for c in df.columns if "Cerebellum" in c or "Cerebellar" in c]
    print(f"Cerebellum columns: {cereb_cols}")

    # Use primary cerebellum column
    cereb_col = "Brain_Cerebellum"
    if cereb_col not in df.columns:
        cereb_col = cereb_cols[0]
        print(f"  Using: {cereb_col}")

    # ── TRMT9B vs ALKBH8 across tissues
    genes = [g for g in GENES_OF_INTEREST if g in df.index]
    missing = [g for g in GENES_OF_INTEREST if g not in df.index]
    if missing:
        print(f"  Genes not in GTEx: {missing}")

    expr = df.loc[genes].T  # tissues × genes
    expr.index.name = "tissue"
    expr.to_csv(RESULTS / "01_trmt9b_alkbh8_expression.tsv", sep="\t")
    print(f"Saved expression table: {expr.shape}")

    # ── TRMT9B / ALKBH8 ratio
    if "TRMT9B" in expr.columns and "ALKBH8" in expr.columns:
        ratio = expr["TRMT9B"] / (expr["ALKBH8"] + 0.1)  # +0.1 to avoid div/0
        ratio_df = pd.DataFrame({
            "TRMT9B_tpm": expr["TRMT9B"],
            "ALKBH8_tpm": expr["ALKBH8"],
            "ratio_TRMT9B_over_ALKBH8": ratio,
        }).sort_values("ratio_TRMT9B_over_ALKBH8", ascending=False)
        ratio_df.to_csv(RESULTS / "01_trmt9b_alkbh8_ratio.tsv", sep="\t")
        print("\nTop 10 tissues by TRMT9B/ALKBH8 ratio:")
        print(ratio_df.head(10).to_string())

    # ── Cerebellum-enriched genes (fold ≥ 5× over median)
    ratio_series = cerebellum_enrichment(df, cereb_col, fold=5.0)
    cereb_enriched = ratio_series[ratio_series >= 5.0].sort_values(ascending=False)
    print(f"\nCerebellum-enriched genes (≥5× median): {len(cereb_enriched)}")

    # Add absolute TPM for context
    out = pd.DataFrame({
        "gene": cereb_enriched.index,
        "cereb_tpm": df.loc[cereb_enriched.index, cereb_col],
        "median_tpm_all_tissues": df.loc[cereb_enriched.index].median(axis=1),
        "cereb_fold_over_median": cereb_enriched.values,
    })
    out = out.sort_values("cereb_fold_over_median", ascending=False)
    out.to_csv(RESULTS / "01_cerebellum_enriched_genes.tsv", sep="\t", index=False)
    print("Saved cerebellum-enriched genes.")
    print(out.head(20).to_string(index=False))

    # Save gene list for downstream scripts
    out["gene"].to_csv(RESULTS / "01_cereb_gene_list.txt", index=False, header=False)

    # ── Summary stats
    trmt9b_tpm = df.loc["TRMT9B"] if "TRMT9B" in df.index else None
    if trmt9b_tpm is not None:
        print(f"\nTRMT9B summary:")
        print(f"  Cerebellum TPM : {trmt9b_tpm.get(cereb_col, 'N/A'):.1f}")
        print(f"  Mean all tissues: {trmt9b_tpm.mean():.1f}")
        print(f"  Median          : {trmt9b_tpm.median():.1f}")
        print(f"  CV              : {trmt9b_tpm.std()/trmt9b_tpm.mean():.3f}")
        top5 = trmt9b_tpm.sort_values(ascending=False).head(5)
        print(f"  Top 5 tissues:\n{top5.to_string()}")

    summary = {
        "n_genes_gtex": int(df.shape[0]),
        "n_tissues": int(df.shape[1]),
        "cereb_col_used": cereb_col,
        "trmt9b_cereb_tpm": float(df.loc["TRMT9B", cereb_col]) if "TRMT9B" in df.index else None,
        "trmt9b_cv": float(df.loc["TRMT9B"].std()/df.loc["TRMT9B"].mean()) if "TRMT9B" in df.index else None,
        "n_cereb_enriched_5x": int(len(cereb_enriched)),
        "trmt9b_sensitive_codons": sorted(TRMT9B_SENSITIVE_CODONS),
    }
    (RESULTS / "01_summary.json").write_text(json.dumps(summary, indent=2))
    print("\nDone. Summary saved to results/01_summary.json")


if __name__ == "__main__":
    main()
