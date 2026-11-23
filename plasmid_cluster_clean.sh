#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# CONFIGURATION & FILEPATHS
# Edit these paths to match your environment before running.
# ==============================================================================
PROJECT_DIR="."
SCRIPTS_DIR="${PROJECT_DIR}/scripts"                  # Folder containing blastani.py, cluster.py, extract_seqs.py
METAGENOME_FASTA="${PROJECT_DIR}/data/metagenomic_plasmids.fna"  # Input metagenomic plasmid contigs
ISOLATE_FASTA_DIR="${PROJECT_DIR}/data/ecoli_isolates"           # Folder containing individual isolate .fna files
RESULTS_DIR="${PROJECT_DIR}/results/plasmid_clustering"

# Separate output directories prevent intermediate files from overwriting each other
META_OUT="${RESULTS_DIR}/01_metagenomic"
ISO_OUT="${RESULTS_DIR}/02_isolates"
COMBINED_OUT="${RESULTS_DIR}/03_combined"

mkdir -p "${META_OUT}" "${ISO_OUT}" "${COMBINED_OUT}"

# ==============================================================================
# ENVIRONMENT SETUP
# ==============================================================================
module load Miniconda3/23.5.2-0
module load SeqKit/2.3.1
module load BLAST+/2.14.0-gompi-2022b
module load Biopython/1.83-foss-2023a

# ==============================================================================
# 1. CLUSTER METAGENOMIC PLASMID SEQUENCES
# ==============================================================================
# From Nayfach et al. 2021:
# "All viral genomes with >50% completeness were clustered into species-level
# vOTUs on the basis of 95% ANI and 85% alignment fraction (AF) of the shorter
# sequence, as recommended by Roux et al."
# Reference: https://github.com/snayfach/MGV/tree/master/ani_cluster

makeblastdb \
    -in "${METAGENOME_FASTA}" \
    -out "${META_OUT}/plasmid_blastdb" \
    -dbtype nucl

# Note: -max_target_seqs is set to >= total input sequences (2266) to ensure all-vs-all hits are retained
blastn \
    -query "${METAGENOME_FASTA}" \
    -db "${META_OUT}/plasmid_blastdb" \
    -out "${META_OUT}/plasmid_blast.tsv" \
    -outfmt '6 std qlen slen' \
    -max_target_seqs 2266 \
    -perc_identity 90

python "${SCRIPTS_DIR}/blastani.py" \
    -i "${META_OUT}/plasmid_blast.tsv" \
    -o "${META_OUT}/plasmid_ani.tsv"

python "${SCRIPTS_DIR}/cluster.py" \
    --fna "${METAGENOME_FASTA}" \
    --ani "${META_OUT}/plasmid_ani.tsv" \
    --out "${META_OUT}/plasmid_clusters.tsv" \
    --min_ani 95 \
    --min_qcov 0 \
    --min_tcov 85

# Extract representative sequences
cut -f1 "${META_OUT}/plasmid_clusters.tsv" > "${META_OUT}/plasmid_sequences_list.txt"

# Local python script to extract sequences from multifasta based on headers
python "${SCRIPTS_DIR}/extract_seqs.py" \
    "${METAGENOME_FASTA}" \
    "${META_OUT}/plasmid_sequences_list.txt" \
    > "${META_OUT}/clustered_plasmid_sequences.fna"

# ==============================================================================
# 2. REPEAT CLUSTERING FOR SEQUENCED E. COLI ISOLATES
# ==============================================================================
cat "${ISOLATE_FASTA_DIR}"/*.fna > "${ISO_OUT}/all_plasmids.fna"

makeblastdb \
    -in "${ISO_OUT}/all_plasmids.fna" \
    -out "${ISO_OUT}/plasmid_blastdb" \
    -dbtype nucl

blastn \
    -query "${ISO_OUT}/all_plasmids.fna" \
    -db "${ISO_OUT}/plasmid_blastdb" \
    -out "${ISO_OUT}/plasmid_blast.tsv" \
    -outfmt '6 std qlen slen' \
    -max_target_seqs 1000 \
    -perc_identity 90

python "${SCRIPTS_DIR}/blastani.py" \
    -i "${ISO_OUT}/plasmid_blast.tsv" \
    -o "${ISO_OUT}/plasmid_ani.tsv"

python "${SCRIPTS_DIR}/cluster.py" \
    --fna "${ISO_OUT}/all_plasmids.fna" \
    --ani "${ISO_OUT}/plasmid_ani.tsv" \
    --out "${ISO_OUT}/plasmid_clusters.tsv" \
    --min_ani 95 \
    --min_qcov 0 \
    --min_tcov 85

# Note: Yields 72 clusters from 192 original sequences

# Extract the representative sequences from the E. coli isolates
awk '{print $1}' "${ISO_OUT}/plasmid_clusters.tsv" > "${ISO_OUT}/isolate_rep_seq_names.txt"

python "${SCRIPTS_DIR}/extract_seqs.py" \
    "${ISO_OUT}/all_plasmids.fna" \
    "${ISO_OUT}/isolate_rep_seq_names.txt" \
    > "${ISO_OUT}/isolate_plasmid_cluster_rep_seqs.fna"

# ==============================================================================
# 3. CLUSTER ISOLATE SEQUENCES TOGETHER WITH ORIGINAL METAGENOMIC SEQUENCES
# ==============================================================================
cat "${ISO_OUT}/all_plasmids.fna" "${METAGENOME_FASTA}" > "${COMBINED_OUT}/full_plasmid_file.fna"

makeblastdb \
    -in "${COMBINED_OUT}/full_plasmid_file.fna" \
    -out "${COMBINED_OUT}/plasmid_blastdb" \
    -dbtype nucl

blastn \
    -query "${COMBINED_OUT}/full_plasmid_file.fna" \
    -db "${COMBINED_OUT}/plasmid_blastdb" \
    -out "${COMBINED_OUT}/plasmid_blast.tsv" \
    -outfmt '6 std qlen slen' \
    -max_target_seqs 1000 \
    -perc_identity 90

python "${SCRIPTS_DIR}/blastani.py" \
    -i "${COMBINED_OUT}/plasmid_blast.tsv" \
    -o "${COMBINED_OUT}/plasmid_ani.tsv"

python "${SCRIPTS_DIR}/cluster.py" \
    --fna "${COMBINED_OUT}/full_plasmid_file.fna" \
    --ani "${COMBINED_OUT}/plasmid_ani.tsv" \
    --out "${COMBINED_OUT}/isolate_and_metagenomic_plasmid_clusters.tsv" \
    --min_ani 95 \
    --min_qcov 0 \
    --min_tcov 85