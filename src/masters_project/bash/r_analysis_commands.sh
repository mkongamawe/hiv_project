#!/usr/bin/env bash
# =============================================================================
# r_analysis_commands.sh — the exact commands used to run the R analysis
#
# This file is both a record and a runner. Keep it up to date: when you run
# something new (a new cohort, a changed option), change it here first, so
# that this file is always what was actually run. Full explanations of each
# step are in src/masters_project/r/README.md.
#
# Usage (from the project root, with `conda activate r_env`):
#   bash src/masters_project/bash/r_analysis_commands.sh setup             # install R packages
#   bash src/masters_project/bash/r_analysis_commands.sh references        # cache Azimuth + Monaco references (needs internet)
#   bash src/masters_project/bash/r_analysis_commands.sh <cohort> <step>   # run one step
#
#   cohort: ucsd | flex_pbmc
#   step  : qc | cluster | annotate | annotate_wnn (flex_pbmc) | de | genesets (ucsd) | all
#
# On the HPC, submit steps as SLURM jobs rather than running on the login node:
#   sbatch -p highmem -c 8 --mem 64G -t 08:00:00 -J ucsd_qc -o logs/%x_%j.out -e logs/%x_%j.err \
#     --wrap "bash src/masters_project/bash/r_analysis_commands.sh ucsd qc"
# =============================================================================

set -euo pipefail

R_DIR="src/masters_project/r"

# -----------------------------------------------------------------------------
# Cohort settings. Edit paths here if data moves.
# -----------------------------------------------------------------------------

# UCSD cohort: 10x 3′, cellranger count, 7 BioSamples stratified by viral load.
UCSD_BASE="/scratch/cmwagwabi/ucsd_cohort"
UCSD_CELLRANGER="$UCSD_BASE/results/ucsd_cohort/cellranger"
UCSD_SRA_TABLE="data/ucsd_cohort/metadata/SraRunTable.csv"
UCSD_OUT="$UCSD_BASE/results/ucsd_cohort/seurat"

# Flex PBMC test cohort: 10x Flex v2, cellranger multi, 4 samples (TotalSeq-C).
# The Nextflow run used --cohort flexv2_pbmc; the R outputs use flex_pbmc.
FLEX_BASE="/scratch/cmwagwabi/flexv2_pbmc"          # check: the BASE used for the Nextflow multi run
FLEX_MULTI="$FLEX_BASE/results/flexv2_pbmc/cellranger_multi"
FLEX_METADATA="$FLEX_BASE/metadata/multi_samples.csv"
FLEX_OUT="$FLEX_BASE/results/flexv2_pbmc/seurat"

# -----------------------------------------------------------------------------
# One-off setup
# -----------------------------------------------------------------------------

# Install / update the project's R packages (uvr.toml + uvr.lock), compiled from
# source with conda's compilers so they match conda's R. Run on a compute node;
# a full build takes 30-60 min. Requires `conda activate r_env` (see README).
setup() {
    : "${CONDA_PREFIX:?Activate the r_env conda environment first}"
    cat > "$HOME/uvr-conda.Makevars" <<EOF
CC = $CONDA_PREFIX/bin/x86_64-conda-linux-gnu-gcc
CXX = $CONDA_PREFIX/bin/x86_64-conda-linux-gnu-g++
CXX17 = $CONDA_PREFIX/bin/x86_64-conda-linux-gnu-g++
FC = $CONDA_PREFIX/bin/x86_64-conda-linux-gnu-gfortran
CPPFLAGS += -I$CONDA_PREFIX/include -I$CONDA_PREFIX/include/freetype2 -I$CONDA_PREFIX/include/harfbuzz -I$CONDA_PREFIX/include/fribidi -I$CONDA_PREFIX/include/libxml2
LDFLAGS += -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib
EOF
    export PKG_CONFIG_PATH="$CONDA_PREFIX/lib/pkgconfig:$CONDA_PREFIX/share/pkgconfig"
    export DOWNLOAD_STATIC_LIBV8=1
    export MAKEFLAGS="-j${SLURM_CPUS_PER_TASK:-4}"
    mkdir -p logs
    R_MAKEVARS_USER="$HOME/uvr-conda.Makevars" UVR_NO_BINARY=1 uvr sync 2>&1 | tee "logs/uvr_sync_$(date +%F).log"
    grep -E "Failed to install|fatal error" "logs/uvr_sync_$(date +%F).log" | sort -u || echo "No build errors."
}

# Download the annotation references once, on a LOGIN node (compute nodes may
# have no internet): the Azimuth human PBMC reference (Zenodo 4546839, md5
# checked) and the Monaco 2019 SingleR reference. hierarchical_annotation.r
# finds them in <out_dir>/objects/ and downloads them itself if absent.
references() {
    local first="$UCSD_OUT/objects" f
    uvr run "$R_DIR/hierarchical_annotation.r" -- --fetch_references --out_dir "$UCSD_OUT"
    mkdir -p "$FLEX_OUT/objects"
    for f in azimuth_pbmc_reference.rds monaco_immune_reference.rds; do
        command cp -f "$first/$f" "$FLEX_OUT/objects/$f"
        echo "Cached: $FLEX_OUT/objects/$f"
    done
}

# -----------------------------------------------------------------------------
# UCSD cohort
# -----------------------------------------------------------------------------

# Step 1a: QC. ViralLoad (control / low / high) becomes `condition`.
# Defaults (3′): mito floor 10%, cap 15%; haemoglobin cap 5% (see README, Decisions log).
ucsd_qc() {
    uvr run "$R_DIR/data_cleaning_3prime.r" -- \
        --cellranger_dir "$UCSD_CELLRANGER" \
        --sra_table "$UCSD_SRA_TABLE" \
        --condition_col ViralLoad \
        --cohort ucsd_cohort \
        --out_dir "$UCSD_OUT"
}

# Step 2: SCTransform, Harmony on sample_id (unsorted PBMC), 30 PCs,
# clusters at 0.2-1.2, markers at 0.6 (22 clusters on 2026-12-02).
ucsd_cluster() {
    uvr run "$R_DIR/clustering.r" -- \
        --input "$UCSD_OUT/objects/ucsd_cohort_qc.rds" \
        --cohort ucsd_cohort \
        --out_dir "$UCSD_OUT"
}

# Step 3: annotation. Cluster 18 removed (lncRNA-dominated, low quality);
# platelets (cluster 20) are dropped by label (--drop_labels default).
ucsd_annotate() {
    uvr run "$R_DIR/hierarchical_annotation.r" -- \
        --input "$UCSD_OUT/objects/ucsd_cohort_clustered.rds" \
        --cohort ucsd_cohort \
        --out_dir "$UCSD_OUT" \
        --remove_clusters 18
}

# Step 4: pseudobulk DE, high vs low viral load (3 vs 3). The single control
# (SAMN16100341) cannot be tested on its own and is left out of the contrast.
# Level 2 first; level 1 has more cells per sample and so more power.
ucsd_de() {
    for level in celltype_l2 celltype_l1; do
        uvr run "$R_DIR/de_pseudobulk.r" -- \
            --input "$UCSD_OUT/objects/ucsd_cohort_annotated.rds" \
            --cohort ucsd_cohort \
            --out_dir "$UCSD_OUT" \
            --contrast high,low \
            --level "$level"
    done
}

# Step 5: gene annotation (name, location, function) and GSEA for each DE run.
# Run once on a LOGIN node (needs internet: MSigDB gene sets and MyGene.info
# summaries are downloaded and cached in $UCSD_OUT/objects/); later runs work
# offline from the cache.
ucsd_genesets() {
    for level in celltype_l2 celltype_l1; do
        uvr run "$R_DIR/de_genesets.r" -- \
            --out_dir "$UCSD_OUT" \
            --run "ucsd_cohort_${level}_high_vs_low"
    done
}

# -----------------------------------------------------------------------------
# Flex PBMC test cohort
# -----------------------------------------------------------------------------

# Step 1b: QC. decontX ambient correction, ADT assay kept. Defaults (Flex):
# mito floor 5% (median ~0.5% in fixed cells), cap 15%.
flex_pbmc_qc() {
    uvr run "$R_DIR/data_cleaning_flex.r" -- \
        --multi_dir "$FLEX_MULTI" \
        --metadata "$FLEX_METADATA" \
        --cohort flex_pbmc \
        --out_dir "$FLEX_OUT"
}

# Step 2: unsorted PBMC, so Harmony on sample_id (the default) is correct.
# For SORTED Flex data use --batch_col pool_id (or donor_id): see README.
flex_pbmc_cluster() {
    uvr run "$R_DIR/clustering.r" -- \
        --input "$FLEX_OUT/objects/flex_pbmc_qc.rds" \
        --cohort flex_pbmc \
        --out_dir "$FLEX_OUT"
}

# Step 3: clusters 15 (stressed T: MT-ND* markers, highest mito) and 20 (low
# UMIs, ~30% ambient contamination, mixed monocyte/T signal) removed after
# reviewing the clustering outputs on 2026-12-03. Cluster 17 added the same day:
# 74/79 of its cells fall in the WNN junk cluster 12 (mito genes, non-specific
# antibody binding), with low UMIs and unusual markers.
flex_pbmc_annotate() {
    uvr run "$R_DIR/hierarchical_annotation.r" -- \
        --input "$FLEX_OUT/objects/flex_pbmc_clustered.rds" \
        --cohort flex_pbmc \
        --out_dir "$FLEX_OUT" \
        --remove_clusters 15,17,20
}

# Step 3 (WNN variant): annotate the joint RNA + protein clusters as well.
# Written under the cohort name flex_pbmc_wnn so nothing above is overwritten.
# Protein helped build these clusters, so the protein validation is no longer
# independent; compare with the RNA-based run above. WNN cluster 12 removed
# (mito genes + non-specific antibody binding: dying/sticky cells, 2026-12-03).
flex_pbmc_annotate_wnn() {
    uvr run "$R_DIR/hierarchical_annotation.r" -- \
        --input "$FLEX_OUT/objects/flex_pbmc_clustered.rds" \
        --cluster_col wsnn_res.0.6 \
        --cohort flex_pbmc_wnn \
        --out_dir "$FLEX_OUT" \
        --remove_clusters 12
}

# -----------------------------------------------------------------------------
# Runner
# -----------------------------------------------------------------------------
usage() {
    sed -n '/^# Usage/,/^# =====/{/^# =====/d;s/^# \{0,1\}//;p;}' "$0"
    exit 1
}

[ $# -ge 1 ] || usage
case "$1" in
    setup)  setup ;;
    references|monaco) references ;;
    ucsd|flex_pbmc)
        cohort="$1"; step="${2:-}"
        [ -n "$step" ] || usage
        case "$step" in
            qc|cluster|annotate|annotate_wnn|de|genesets)
                declare -F "${cohort}_${step}" >/dev/null || { echo "No step ${step} for ${cohort}" >&2; exit 1; }
                "${cohort}_${step}" ;;
            all) "${cohort}_qc"; "${cohort}_cluster"; "${cohort}_annotate" ;;
            *) usage ;;
        esac
        ;;
    *) usage ;;
esac
