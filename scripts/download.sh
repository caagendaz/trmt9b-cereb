#!/usr/bin/env bash
# Download all data needed for the TRMT9B cerebellum analysis
set -euo pipefail
cd "$(dirname "$0")/../data"

echo "=== Downloading GTEx v10 median TPM ==="
curl -sSL -o gtex_v10_median_tpm.gct.gz \
  "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"
echo "  GTEx downloaded: $(du -sh gtex_v10_median_tpm.gct.gz | cut -f1)"

echo "=== Downloading Human CDS from Ensembl GRCh38 release 112 ==="
curl -sSL -o human_cds.fa.gz \
  "https://ftp.ensembl.org/pub/release-112/fasta/homo_sapiens/cds/Homo_sapiens.GRCh38.cds.all.fa.gz"
echo "  CDS downloaded: $(du -sh human_cds.fa.gz | cut -f1)"

echo "=== Downloading GTEx tissue metadata ==="
curl -sSL -o gtex_tissue_colors.tsv \
  "https://storage.googleapis.com/adult-gtex/references/v10/metadata-files/colors.tsv"

echo ""
echo "All downloads complete. Files in data/:"
ls -lh
