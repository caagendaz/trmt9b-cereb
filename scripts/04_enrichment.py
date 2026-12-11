"""
04_enrichment.py
----------------
Step 4: GO and pathway enrichment on the high-TSS cerebellar genes.

If TRMT9B-sensitive codons are specifically needed in the cerebellum, the most
sensitive cerebellar genes should be enriched for synaptic / neurotransmission
/ Purkinje-cell GO terms.

Also runs: enrichment of TRMT9B-sensitive genes in known cerebellar disease genes.

Outputs:
  results/04_go_enrichment.tsv      — GO BP enrichment table
  results/04_top_sensitive_genes.tsv — the cerebellar genes with highest TSS
"""

import json
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"


def run_go_enrichment(gene_list: list[str], background: list[str], label: str) -> pd.DataFrame:
    """
    Run GO enrichment via gseapy enrichr (Enrichr API).
    """
    try:
        import gseapy as gp
        databases = [
            "GO_Biological_Process_2023",
            "GO_Molecular_Function_2023",
            "KEGG_2021_Human",
            "Reactome_2022",
        ]
        all_results = []
        for db in databases:
            try:
                enr = gp.enrichr(
                    gene_list=gene_list,
                    gene_sets=db,
                    background=background,
                    outdir=None,
                    verbose=False,
                )
                res = enr.results.copy()
                res["database"] = db
                all_results.append(res)
                sig = res[res["Adjusted P-value"] < 0.05]
                print(f"  {db}: {len(sig)} significant terms")
            except Exception as e:
                print(f"  {db}: failed ({e})")
        if all_results:
            return pd.concat(all_results, ignore_index=True)
        return pd.DataFrame()
    except ImportError:
        print("  gseapy not installed — skipping GO enrichment")
        return pd.DataFrame()


def main():
    # Load merged gene groups
    groups_path = RESULTS / "03_gene_groups.tsv"
    if not groups_path.exists():
        raise FileNotFoundError("Run 03_cerebellum_genes.py first")

    merged = pd.read_csv(groups_path, sep="\t")
    print(f"Loaded {len(merged)} genes from step 03")

    # Background = all genes with expression data
    background = merged["gene"].tolist()

    # ── Target 1: High-TSS cerebellar genes (top quartile TSS + cerebellar group)
    cereb = merged[merged["group"] == "Cerebellar-enriched"].copy()
    tss_75th = cereb["tss"].quantile(0.75)
    high_tss_cereb = cereb[cereb["tss"] >= tss_75th]["gene"].tolist()
    print(f"\nHigh-TSS cerebellar genes (top 25% TSS within cerebellar-enriched): {len(high_tss_cereb)}")
    print("Sample:", high_tss_cereb[:10])

    # Save these genes
    top_cereb = cereb.sort_values("tss", ascending=False).head(100)
    top_cereb.to_csv(RESULTS / "04_top_sensitive_genes.tsv", sep="\t", index=False)

    # ── Target 2: All high-TSS genes regardless of group
    all_high_tss = merged[merged["tss"] >= merged["tss"].quantile(0.90)]["gene"].tolist()
    print(f"All high-TSS genes (top 10%): {len(all_high_tss)}")

    # ── Run enrichment
    print("\nRunning GO enrichment for high-TSS cerebellar genes ...")
    go_results = run_go_enrichment(high_tss_cereb, background, "high_tss_cerebellar")

    if not go_results.empty:
        # Sort and filter
        go_results = go_results.sort_values("Adjusted P-value")
        sig = go_results[go_results["Adjusted P-value"] < 0.05]
        print(f"\nSignificant GO terms (FDR < 0.05): {len(sig)}")
        if len(sig):
            print(sig[["Term","Adjusted P-value","Odds Ratio","Genes","database"]].head(20).to_string(index=False))
        go_results.to_csv(RESULTS / "04_go_enrichment.tsv", sep="\t", index=False)
    else:
        # Fallback: simple hypergeometric test against known synaptic genes
        print("Running fallback hypergeometric test against synaptic gene sets ...")
        from scipy.stats import hypergeom

        # Known synapse/cerebellum gene sets (curated from literature)
        synaptic_genes = {
            "Purkinje_markers": {"CALB1","CALB2","GRID2","GRM1","ITPR1","CBLN1","CBLN3",
                                  "PCP2","PCP4","CA8","VSNL1","RORA","SKOR2"},
            "Glutamate_signaling": {"GRIA1","GRIA2","GRIN1","GRIN2A","GRM1","GRM5","SHANK1","SHANK3"},
            "LTD_plasticity": {"GRID2","GRM1","ITPR1","PKC","CALB1","CBLN1"},
            "tRNA_modification_disease": {"TRMT1","TRMT2A","NSUN2","WDR4","METTL1",
                                           "TRMT10A","TSEN54","TSEN2"},
        }

        results = []
        N = len(background)  # total genes
        for name, gene_set in synaptic_genes.items():
            K = len([g for g in background if g in gene_set])  # genes in set
            n = len(high_tss_cereb)  # drawn
            k = len([g for g in high_tss_cereb if g in gene_set])  # overlap
            if K == 0:
                continue
            p = hypergeom.sf(k-1, N, K, n)
            results.append({
                "gene_set": name,
                "N_background": N,
                "K_in_set": K,
                "n_query": n,
                "k_overlap": k,
                "overlap_genes": ",".join([g for g in high_tss_cereb if g in gene_set]),
                "p_hypergeometric": round(p, 4),
            })

        if results:
            res_df = pd.DataFrame(results).sort_values("p_hypergeometric")
            res_df.to_csv(RESULTS / "04_go_enrichment.tsv", sep="\t", index=False)
            print(res_df.to_string(index=False))

    # ── TSS distribution comparison — key numbers for paper
    summary = {}
    for grp in ["Cerebellar-enriched", "Housekeeping", "Cerebellar-depleted"]:
        sub = merged[merged["group"] == grp]["tss"]
        if len(sub):
            summary[grp] = {
                "n": len(sub),
                "mean": round(sub.mean(), 4),
                "median": round(sub.median(), 4),
                "std": round(sub.std(), 4),
            }

    (RESULTS / "04_summary.json").write_text(json.dumps(summary, indent=2))
    print("\nGroup TSS summary saved.")
    print(json.dumps(summary, indent=2))
    print("\nDone. See results/04_*")


if __name__ == "__main__":
    main()
