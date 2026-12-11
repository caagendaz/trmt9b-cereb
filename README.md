# TRMT9B Cerebellum Investigation

Why does TRMT9B — a tRNA wobble-uridine methyltransferase — peak at ~100 TPM in the
cerebellum while sitting near zero in most other tissues? Its paralog ALKBH8 handles
global wobble-uridine modification ubiquitously, yet TRMT9B is brain-enriched. This
project investigates the mechanistic basis computationally.

## Hypothesis

If TRMT9B modifies a subset of tRNAs specifically active in the cerebellum, then:
1. Genes highly expressed in cerebellum should be enriched for TRMT9B-dependent codons
   (AGA/Arg, GAA/Glu, AAA/Lys, CAA/Gln, TTC/Glu — the wobble-U decoded codons)
2. The gap between TRMT9B and ALKBH8 expression across tissues should correlate with
   the codon demand in those tissues
3. Cerebellar-specific proteins should have higher rates of TRMT9B-sensitive codons
   than housekeeping proteins

## Analysis pipeline

```
1. download.sh          — fetch GTEx v10 median TPM + human CDS from Ensembl
2. 01_gtex_trmt9b.py    — TRMT9B vs ALKBH8 expression across 54 tissues; identify
                          tissues where TRMT9B/ALKBH8 ratio is highest
3. 02_codon_index.py    — build tRNA Adaptation Index (tAI) for every human CDS
                          using TRMT9B-dependent codons as the sensitive set
4. 03_cerebellum_genes.py — split genes into cerebellum-enriched vs housekeeping;
                           compare their TRMT9B-sensitive codon usage distributions
5. 04_enrichment.py     — GO/pathway enrichment on highest-sensitivity genes
6. 05_visualize.py      — publication-quality plots of all findings
```

## Key definitions

- **TRMT9B-sensitive codons**: AGA (Arg-UCU tRNA), GAA (Glu-UUC), AAA (Lys-UUU),
  CAA (Gln-UUG), GGA (Gly-UCC) — decoded by tRNAs whose wobble-U requires mcm5U
  modification (the Trm9/ALKBH8/TRMT9B substrate family)
- **Cerebellar enrichment**: GTEx cerebellum TPM ≥ 5× median across all tissues
- **TRMT9B sensitivity score**: fraction of a gene's codons that are TRMT9B-dependent,
  weighted by codon position (runs of sensitive codons count more)

## Data sources

- GTEx v10 bulk RNA-seq median TPM: Google Cloud Storage
- Human CDS sequences: Ensembl GRCh38 release 110
- tRNA modification substrates: MODOMICS + Lentini et al. 2018 (PMID: 30487604)
- TRMT9B synaptic function: Hogan et al. 2023 (PMID: 37642556)

## Setup

```bash
pip install -r requirements.txt
bash scripts/download.sh
python scripts/01_gtex_trmt9b.py
python scripts/02_codon_index.py
python scripts/03_cerebellum_genes.py
python scripts/04_enrichment.py
python scripts/05_visualize.py
```
