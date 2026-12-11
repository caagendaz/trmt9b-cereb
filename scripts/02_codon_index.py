"""
02_codon_index.py
-----------------
Step 2: For every human protein-coding gene, compute a TRMT9B Sensitivity Score (TSS):
the fraction of codons that are decoded by wobble-U modified tRNAs (the TRMT9B/ALKBH8
substrate family).

Also flags genes with RUNS of sensitive codons (≥3 consecutive) — these are most
likely to stall translation when wobble-U modification is absent.

Outputs:
  results/02_codon_scores.tsv  — one row per gene with TSS + run stats
  results/02_codon_scores.json — same, for downstream Python consumption
"""

import gzip, re, json
from pathlib import Path
from collections import Counter
import pandas as pd
import numpy as np
from Bio import SeqIO
from tqdm import tqdm

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

# TRMT9B-sensitive codons: decoded by tRNAs whose wobble-U requires mcm5U modification
# Primary substrates of the Trm9/ALKBH8/TRMT9B enzyme family
# References: Lentini 2018, Deng 2015 (yeast), Hogan 2023 (TRMT9B Drosophila)
SENSITIVE = {
    "AGA",  # Arg  — tRNAArg(UCU)  mcm5U34
    "GAA",  # Glu  — tRNAGlu(UUC)  mcm5U34
    "GAG",  # Glu  — tRNAGlu(UUC)  wobble extension
    "AAA",  # Lys  — tRNALys(UUU)  mcm5s2U34
    "AAG",  # Lys  — tRNALys(UUU)  wobble
    "CAA",  # Gln  — tRNAGln(UUG)  mcm5U34
    "CAG",  # Gln  — tRNAGln(UUG)  wobble
    "GGA",  # Gly  — tRNAGly(UCC)  mcm5U34
}

# Strict set: codons with strongest experimental evidence of TRMT9B/Trm9 dependence
SENSITIVE_STRICT = {"AGA", "GAA", "AAA", "CAA", "GGA"}

STOP_CODONS = {"TAA", "TAG", "TGA", "UAA", "UAG", "UGA"}


def parse_ensembl_cds(path: Path):
    """
    Parse Ensembl CDS FASTA. Header format:
    >ENST... gene:ENSG... gene_symbol:SYMBOL ...
    Yields (gene_symbol, ensg_id, sequence).
    """
    print(f"Parsing CDS from {path.name} ...")
    seen_genes = {}
    opener = gzip.open if str(path).endswith(".gz") else open

    with opener(path, "rt") as f:
        for rec in SeqIO.parse(f, "fasta"):
            desc = rec.description
            # Extract gene symbol
            sym_match = re.search(r"gene_symbol:(\S+)", desc)
            ensg_match = re.search(r"gene:(\S+)", desc)
            if not sym_match or not ensg_match:
                continue
            sym  = sym_match.group(1)
            ensg = ensg_match.group(1).split(".")[0]  # strip version
            seq  = str(rec.seq).upper().replace("U", "T")

            # Keep longest CDS per gene
            if sym not in seen_genes or len(seq) > len(seen_genes[sym][1]):
                seen_genes[sym] = (ensg, seq)

    print(f"  {len(seen_genes)} unique genes")
    return seen_genes


def codon_score(seq: str) -> dict:
    """
    Given a CDS (must be divisible by 3, starts with ATG, ends with stop),
    return codon usage stats and TRMT9B sensitivity metrics.
    """
    # Codon-ify
    codons = [seq[i:i+3] for i in range(0, len(seq)-2, 3)
              if len(seq[i:i+3]) == 3]
    # Remove stop codon if present at end
    if codons and codons[-1] in STOP_CODONS:
        codons = codons[:-1]

    if not codons:
        return {}

    n = len(codons)
    sensitive_flags = [c in SENSITIVE for c in codons]
    strict_flags    = [c in SENSITIVE_STRICT for c in codons]

    # Fraction sensitive
    tss        = sum(sensitive_flags) / n
    tss_strict = sum(strict_flags) / n

    # Codon counts
    counts = Counter(codons)

    # Run detection: consecutive sensitive codons
    max_run = 0
    n_runs_3plus = 0
    cur_run = 0
    for flag in sensitive_flags:
        if flag:
            cur_run += 1
            if cur_run > max_run:
                max_run = cur_run
        else:
            if cur_run >= 3:
                n_runs_3plus += 1
            cur_run = 0
    if cur_run >= 3:
        n_runs_3plus += 1

    return {
        "n_codons": n,
        "tss": round(tss, 4),               # TRMT9B Sensitivity Score (broad)
        "tss_strict": round(tss_strict, 4), # strict evidence only
        "max_sensitive_run": max_run,
        "n_runs_3plus": n_runs_3plus,
        "n_AGA": counts.get("AGA", 0),      # Arg — most studied in yeast
        "n_GAA": counts.get("GAA", 0),      # Glu
        "n_AAA": counts.get("AAA", 0),      # Lys
        "n_CAA": counts.get("CAA", 0),      # Gln
        "n_GGA": counts.get("GGA", 0),      # Gly
        "cds_len_nt": len(seq),
    }


def main():
    cds_path = DATA / "human_cds.fa.gz"
    if not cds_path.exists():
        raise FileNotFoundError(f"CDS file not found: {cds_path}\nRun: bash scripts/download.sh")

    genes = parse_ensembl_cds(cds_path)
    print(f"Computing codon scores for {len(genes)} genes ...")

    rows = []
    for sym, (ensg, seq) in tqdm(genes.items(), unit="gene"):
        stats = codon_score(seq)
        if not stats:
            continue
        rows.append({"gene": sym, "ensembl_id": ensg, **stats})

    df = pd.DataFrame(rows).sort_values("tss", ascending=False)
    df.to_csv(RESULTS / "02_codon_scores.tsv", sep="\t", index=False)

    # JSON for quick lookup downstream
    lookup = {r["gene"]: {k: v for k, v in r.items() if k != "gene"}
              for r in df.to_dict("records")}
    (RESULTS / "02_codon_scores.json").write_text(json.dumps(lookup))

    # Summary stats
    print(f"\nCodon score summary:")
    print(df[["tss","tss_strict","max_sensitive_run","n_runs_3plus"]].describe().round(4))

    # Genes with highest TRMT9B sensitivity
    print("\nTop 20 genes by TRMT9B Sensitivity Score (broad):")
    print(df[["gene","tss","tss_strict","max_sensitive_run","n_runs_3plus","n_codons"]]
          .head(20).to_string(index=False))

    # Print a few known cerebellar genes for reference
    cereb_genes = ["CALB1","CALB2","GRID2","GRM1","ITPR1","CBLN1","CBLN3",
                   "PURKINJE","PCP2","PCP4","CA8","VSNL1"]
    found = [g for g in cereb_genes if g in df["gene"].values]
    if found:
        print(f"\nKnown Purkinje/cerebellar genes found in CDS:")
        print(df[df["gene"].isin(found)][["gene","tss","tss_strict","max_sensitive_run"]]
              .to_string(index=False))

    # Save high-sensitivity gene list (top 10%)
    top10pct = df[df["tss"] >= df["tss"].quantile(0.90)]
    top10pct["gene"].to_csv(RESULTS / "02_high_sensitivity_genes.txt", index=False, header=False)
    print(f"\nHigh-sensitivity genes (top 10%): {len(top10pct)}")
    print(f"TSS threshold (90th pct): {df['tss'].quantile(0.90):.4f}")
    print("\nDone. Outputs in results/02_*")


if __name__ == "__main__":
    main()
