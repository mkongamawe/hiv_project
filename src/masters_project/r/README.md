# scRNA-seq Downstream Analysis (R / Seurat)

These scripts take the Cell Ranger count matrices produced by the [Nextflow pipeline](../nextflow/README.md) and carry them through quality control, clustering and cell type annotation. Pseudobulk differential expression (DESeq2) and regulon inference (SCENIC) come next and are not written yet.

Every script is a command-line program: it takes its inputs and settings as `--options`, writes tables, figures and a Seurat object, and prints timestamped progress messages. Nothing is hard-coded to one cohort, so the same scripts run the UCSD 3′ cohort, the Flex PBMC test data and, later, your own sorted Flex samples.

The exact commands used for each cohort are kept in [`../bash/r_analysis_commands.sh`](../bash/r_analysis_commands.sh). **Update that file whenever you run something new**, so the commands and this README remain a record of what was done.

## Pipeline overview

```mermaid
flowchart TD
    NF[("Nextflow output<br/>Cell Ranger matrices")]

    subgraph S1 ["1. QC and filtering (one script per chemistry)"]
        Q3["data_cleaning_3prime.r<br/>cellranger count (3′ / 5′)<br/>SoupX ambient correction"]
        QF["data_cleaning_flex.r<br/>cellranger multi (Flex)<br/>decontX, ADT assay"]
    end

    QC[("&lt;cohort&gt;_qc.rds")]

    S2["2. clustering.r<br/>SCTransform v2 → PCA → Harmony<br/>→ clusters, UMAP / t-SNE, markers"]
    CL[("&lt;cohort&gt;_clustered.rds")]

    S3["3. hierarchical_annotation.r<br/>L1 lineage: marker sets + SingleR (Monaco)<br/>L2 subtype: re-cluster within lineage"]
    AN[("&lt;cohort&gt;_annotated.rds")]

    S4["4. de_pseudobulk.r<br/>sum counts per sample × cell type<br/>DESeq2 + edgeR QL"]
    S5["5. SCENIC regulons<br/>(to do)"]

    NF -->|count mode| Q3
    NF -->|multi mode| QF
    Q3 --> QC
    QF --> QC
    QC --> S2 --> CL --> S3 --> AN
    AN --> S4
    AN --> S5
```

| Step | Script | Input | Main output |
| --- | --- | --- | --- |
| 1a | [`data_cleaning_3prime.r`](data_cleaning_3prime.r) | `cellranger/<sample>/outs/` | `objects/<cohort>_qc.rds` |
| 1b | [`data_cleaning_flex.r`](data_cleaning_flex.r) | `cellranger_multi/<pool>/outs/per_sample_outs/` | `objects/<cohort>_qc.rds` |
| 2 | [`clustering.r`](clustering.r) | `<cohort>_qc.rds` | `objects/<cohort>_clustered.rds` |
| 3 | [`hierarchical_annotation.r`](hierarchical_annotation.r) | `<cohort>_clustered.rds` | `objects/<cohort>_annotated.rds` |
| 4 | [`de_pseudobulk.r`](de_pseudobulk.r) | `<cohort>_annotated.rds` | `tables/de/<run>/`, `objects/<cohort>_pseudobulk_<level>.rds` |
| – | [`qc_utils.r`](qc_utils.r) | – | Shared functions, sourced by all of the above |

Other files: `time_to_cd4_recovery.r` is a separate clinical figure script and is not part of this pipeline. `data_cleaning.r` is the original stub and has been replaced by the two 1a/1b scripts; it can be deleted.

Each cohort is analysed **separately**. The UCSD (3′) and Flex PBMC test cohorts are different studies and are not integrated with each other. Cross-sample integration within a study is handled by Harmony in step 2.

## Setup

### R environment

R packages are managed with uvr (`uvr.toml` + `uvr.lock` at the project root), not renv and not conda. Conda supplies only R itself, the compilers and the system libraries that R packages compile against.

On the HPC, the conda environment `r_env` is deliberately lean. Create it once:

```bash
mamba create -n r_env -c conda-forge -y \
  r-base=4.5.3 compilers make cmake pkg-config pandoc rust \
  zlib bzip2 xz liblzma-devel libcurl openssl libxml2 libxml2-devel \
  glpk gmp gsl libuv icu \
  libpng libjpeg-turbo libtiff libwebp freetype fontconfig \
  harfbuzz libharfbuzz-devel fribidi cairo \
  xorg-xorgproto xorg-libx11 xorg-libxext xorg-libxrender xorg-libxt
```

Do **not** install `r-*` packages into this environment. If uvr and conda both provide a package, versions drift apart and compiled packages crash.

### Installing the R packages

All packages are built from source with conda's compilers, so they match conda's R. The commands are in `r_analysis_commands.sh` (`setup` step). In short:

```bash
conda activate r_env
# Makevars pointing R at conda's compilers and headers (written by the setup step)
export PKG_CONFIG_PATH="$CONDA_PREFIX/lib/pkgconfig:$CONDA_PREFIX/share/pkgconfig"
export DOWNLOAD_STATIC_LIBV8=1
R_MAKEVARS_USER=~/uvr-conda.Makevars UVR_NO_BINARY=1 uvr sync
```

Run it on a compute node (`srun ... --pty bash`); the first full build takes 30–60 minutes. Later syncs only build what changed.

To add a package: `uvr add <pkg>` (CRAN), `uvr add --bioc <pkg>` (Bioconductor) or `uvr add user/repo` (GitHub). Then commit `uvr.toml` and `uvr.lock`, and run `uvr sync` on every machine.

### Running a script

Always run from the **project root** through uvr, so the project library is used:

```bash
uvr run src/masters_project/r/<script>.r -- --option value ...
uvr run src/masters_project/r/<script>.r -- --help     # every option with its default
```

For an interactive R console in the project environment, use the arf launcher at the project root: `./.r-uv-arf`.

## Sample metadata conventions

Every Seurat object these scripts write carries the same metadata columns. This lets every later step work the same way on any cohort:

| Column | Meaning | Default if not supplied |
| --- | --- | --- |
| `sample_id` | One Cell Ranger sample (3′: BioSample; Flex: probe-barcoded sample) | required |
| `donor_id` | Person the cells came from | `sample_id` |
| `condition` | Biological group for DE (e.g. viral load stratum) | `NA` |
| `sort_population` | `B`, `T`, `Mono`, `Other` or `unsorted` | `unsorted` |
| `pool_id` | GEM well / Flex pool | `sample_id` |
| `batch` | Technical batch | `pool_id` |
| `chemistry` | `10x_3prime` or `10x_flex` | set by the script |
| `cohort` | Cohort name (`--cohort`) | set by the script |

Use `--condition_col`, `--donor_col` and `--sort_col` to copy your own column names into these, e.g. `--condition_col ViralLoad`. Any other metadata columns are carried along unchanged.

## Step 1: QC and filtering

There are two scripts because 3′ and Flex data behave differently (see the table below). Both share the same logic from `qc_utils.r` and produce the same kind of object.

### What happens to each sample

1. **Read** the Cell Ranger filtered matrix. Cell barcodes become `<sample_id>_<barcode>`, so they stay unique after merging.
2. **Ambient RNA correction.** This removes the "soup" of free RNA that leaks into every droplet.
3. **QC metrics**: UMIs (`nCount_RNA`), genes (`nFeature_RNA`), % mitochondrial, % ribosomal, % haemoglobin, and complexity (`log10(genes)/log10(UMIs)`).
4. **Hard minimums.** Barcodes below `min_counts` / `min_features` are removed before doublet calling, because they are empty droplets or debris.
5. **Doublets** with scDblFinder, per sample, on the uncorrected counts.
6. **Adaptive outlier flags.** Cut-offs are computed per sample from the median ± a number of MADs (median absolute deviations), then capped by hard limits. This adapts to each sample's depth and to each sorted population.
7. **Remove** flagged cells and doublets. Every cell's fate and the reason are logged.

### 3′ vs Flex

| | `data_cleaning_3prime.r` | `data_cleaning_flex.r` |
| --- | --- | --- |
| Cell Ranger mode | `count` | `multi` |
| Ambient correction | SoupX (needs the raw matrix), falls back to decontX if SoupX cannot estimate contamination | decontX (Flex has no per-sample raw matrix; ambient RNA is low in fixed cells) |
| Mitochondrial genes | Always measured | Probe set may lack MT genes. If fewer than `--min_mt_genes` (5) are present, % mito is reported but not filtered |
| Antibodies | – | TotalSeq-C counts kept as an `ADT` assay |
| Sample metadata | `--samplesheet`, or `--sra_table` (runs collapsed to BioSample) | `--metadata`: `multi_samples.csv` from the pipeline, plus extra columns |

### Thresholds

The defaults live at the top of each script (`default_thr`). They can be overridden per sorted population with a `--thresholds` CSV, which is useful when monocytes and lymphocytes are sorted into separate samples:

```csv
sort_population,min_counts,max_percent_mt
default,,20
Mono,800,25
```

Blank cells inherit the default. Columns: `min_counts`, `min_features`, `max_counts`, `max_features`, `max_percent_mt`, `mt_cut_floor`, `max_percent_hb`, `min_complexity`, `nmads_counts`, `nmads_mt`, `min_adt_counts`.

How the mito cut-off is chosen: `min(max_percent_mt, max(mt_cut_floor, median + nmads_mt × MAD))`. It follows the sample's own distribution, but is never below the floor or above the cap.

| Setting | 3′ default | Flex default | Why |
| --- | --- | --- | --- |
| `min_counts` / `min_features` | 500 / 200 | 500 / 200 | Removes empty droplets and debris |
| `nmads_counts` | 5 | 5 | Lenient on UMIs/genes; doublets are handled by scDblFinder |
| `max_percent_mt` | 15 | 15 | Hard cap for damaged cells |
| `mt_cut_floor` | **10** | 5 | 3′: raised from 5 after the UCSD run (see Decisions). Flex: median mito is ~0.5%, so 5% is already ~10× the median |
| `max_percent_hb` | **5** | off | 3′: red blood cells with 25–68% haemoglobin were getting through |
| `min_complexity` | 0.8 | 0.8 | Low-complexity barcodes are usually low quality |

### Outputs (`<out_dir>/`)

| File | Use it to |
| --- | --- |
| `objects/<cohort>_qc.rds` | Input for step 2. RNA = ambient-corrected counts; `RNA_uncorrected` = original counts (for pseudobulk); `ADT` for Flex |
| `tables/qc/<cohort>_qc_retention.csv` | **Check first.** Cells per sample at each stage, doublets, % retained, medians |
| `tables/qc/<cohort>_qc_cutoffs.csv` | The cut-offs actually applied per sample |
| `tables/qc/<cohort>_cell_qc_log.csv.gz` | Every cell, its metrics and why it was removed (`qc_reason`) |
| `tables/qc/<cohort>_samples.csv` | The sample table the script used |
| `figures/qc/<cohort>_qc_violins.png` | Retained vs removed cells per metric and sample |
| `figures/qc/*_counts_vs_genes.png`, `*_doublet_scores.png`, `*_cell_fate.png`, `*_ambient_contamination.png` | Supporting QC plots |
| `figures/qc/*_rna_vs_adt.png` | Flex only |

**What to check:** retention is usually 75–95% for PBMC. If a cut-off removes many cells that look normal on the violins, count how many sit just above it:

```r
log <- readr::read_csv("tables/qc/<cohort>_cell_qc_log.csv.gz")
log |> dplyr::filter(qc_reason == "high_mt") |>
  dplyr::mutate(band = cut(percent_mt, c(0, 10, 15, 100))) |>
  dplyr::count(sample_id, band)
```

## Step 2: Clustering

[`clustering.r`](clustering.r) takes the QC'd object of one cohort and does the following:

1. **SCTransform v2 per batch.** RNA layers are split by `--batch_col`, so each sample's depth is modelled separately. glmGamPoi is used automatically for speed.
2. **Variable features**, minus ribosomal, mitochondrial and haemoglobin genes, so they do not drive the PCs.
3. **PCA**, plus an elbow plot to choose `--npcs` (default 30).
4. **Harmony** on `--batch_col` (default `sample_id`). Harmony changes only the low-dimensional embedding used for UMAP and clustering. Counts are untouched, so the pseudobulk DE in step 4 is not affected by the correction.
5. **Clustering** (Louvain) at several resolutions, plus a clustree plot to see how clusters split as resolution rises.
6. **UMAP and t-SNE** on Harmony, plus an uncorrected UMAP for comparison.
7. **Markers** per cluster at `--resolution` (default 0.6). This is a Wilcoxon test, sped up by presto.

### Choosing the batch column: important for sorted data

Harmony removes whatever differs between batches. If every batch contains only one sorted population (for example, each Flex sample is only T cells or only monocytes), Harmony would treat **cell type** as the batch effect and merge the populations. The script detects this and stops. For sorted designs use a batch that spans populations:

- `--batch_col pool_id`: multiplexed Flex, where each pool holds several populations
- `--batch_col donor_id`: if the donor effect is stronger than the pool effect

For unsorted PBMC (UCSD, the Flex PBMC test), `sample_id` is right.

### Protein (antibody capture) and WNN

If the object has an `ADT` assay (Flex or CITE-seq with antibody capture), `clustering.r` also does the following. Use `--no_wnn` to skip it.

1. **CLR-normalises** the protein counts across cells (`margin = 2`, the standard for antibody data).
2. **Builds a protein embedding:** PCA on informative antibodies (detected in ≥ 1% of cells; **isotype controls excluded**), then Harmony with the same `--batch_col`. `--adt_npcs` (default 18) sets how many protein PCs are used.
3. **WNN joint clustering** (weighted nearest neighbours; Hao et al. 2021). For each cell, it learns how much to trust RNA and protein, combines them in one graph, and clusters at the same resolutions. Results go in `wsnn_res.<r>`, with a `wnn.umap` reduction and per-cell `RNA.weight` / `ADT.weight`.
4. **Keeps the RNA-only clusters as the default.** The protein data can then still *independently* check them in step 3. The WNN clusters sit alongside.

Two clusterings, two jobs: **RNA-only + protein validation** is the independent check, and **WNN** is the best partition of the cells. Comparing them is informative. Where WNN splits an RNA cluster (e.g. naive vs memory T cells by CD45RA/CD45RO protein), protein adds resolution. The **adjusted Rand index** (logged and stored in `obj@misc$clustering$wnn`) summarises agreement: 1 = identical, 0 = chance.

Protein names differ between panels (`Hu.CD4_RPA.T4`, `CD4_TotalSeqB`, `Hu.HLA.DR`). `qc_utils.r::find_adt()` matches proteins on a normalised name with common aliases (CD8/CD8a, CD279/PD-1, CD197/CCR7, …). Isotype controls are recognised by `isotype`, `control` or `ctrl` in the name.

**Feature reference for your own study:** `cellranger multi` needs a feature-reference CSV listing exactly your panel's antibodies and barcode sequences. Get it from the antibody supplier for your cocktail and lot, or assemble it from each antibody's datasheet. Columns: `id,name,read,pattern,sequence,feature_type`. Take `read` and `pattern` from the supplier for your TotalSeq format, check that format is compatible with your Flex chemistry, and include isotype controls.

### Outputs

| File | Use it to |
| --- | --- |
| `objects/<cohort>_clustered.rds` | Input for step 3. Cluster columns are `SCT_snn_res.<r>`; settings are stored in `obj@misc$clustering` |
| `figures/clustering/<cohort>_umap_harmony_before_after.png` | **Check first.** After Harmony, batches should mix within each cell type |
| `figures/clustering/<cohort>_clustree.png`, `tables/clustering/*_clusters_per_resolution.csv` | Choose the resolution |
| `figures/clustering/<cohort>_canonical_markers_dotplot.png` | First look at cell identities (T, NK, B, plasma, monocytes, DC, platelets, proliferating) |
| `tables/clustering/<cohort>_cluster_summary.csv` | Per cluster: size, number of batches, `max_batch_pct`, median UMIs, mito, doublet score |
| `tables/clustering/<cohort>_markers_all.csv`, `*_markers_top10.csv` | Marker genes per cluster |
| `figures/clustering/*_umap_overview.png`, `*_umap_by_condition.png`, `*_tsne_clusters.png`, `*_qc_by_cluster.png`, `*_cluster_composition.png`, `*_elbow.png` | Supporting plots |

With an ADT assay, these are added:

| File | Use it to |
| --- | --- |
| `figures/clustering/<cohort>_adt_canonical_by_rna_cluster.png` | Canonical proteins on the RNA-only clusters: a first look at protein agreement |
| `figures/clustering/<cohort>_wnn_vs_rna_umap.png`, `*_rna_vs_wnn_heatmap.png`, `tables/clustering/*_rna_vs_wnn_clusters.csv` | How WNN clusters relate to RNA clusters (which RNA clusters protein splits or merges) |
| `figures/clustering/<cohort>_wnn_rna_weight.png` | Per WNN cluster: how much RNA vs protein drove the neighbours |
| `tables/clustering/<cohort>_wnn_markers_protein.csv`, `*_wnn_markers_rna.csv`, `figures/clustering/*_wnn_markers_protein_dotplot.png` | Protein and gene markers of the WNN clusters |
| `tables/clustering/<cohort>_wnn_clusters_per_resolution.csv` | WNN clusters per resolution |

**What to check in `cluster_summary.csv`:**

- `max_batch_pct` > ~70%: the cluster is mostly one sample. That is either a batch artefact or real biology found in one donor (for example, UCSD plasmablasts come mostly from SAMN16100346).
- Low `median_features` combined with markers that are mostly unnamed lncRNAs (`ENSG…`): a low-quality cluster. Remove it in step 3 with `--remove_clusters`.
- High `median_doublet_score`: possible doublets. Proliferating cells naturally score higher, so check their markers first.

## Step 3: Hierarchical annotation

[`hierarchical_annotation.r`](hierarchical_annotation.r) labels cells at two levels. It uses independent lines of evidence, so that where they disagree it points you to what needs a human look.

### Evidence

**Azimuth is the favoured reference** (added 2026-12-04). It is the Hao et al. 2021 human PBMC atlas: 36,433 single cells with 228 surface proteins measured on the same cells, so its 30 level-2 labels (e.g. `CD8 TEM`, `gdT`, `Treg`, `NK_CD56bright`, `B intermediate`, `cDC1`/`cDC2`, `HSPC`) were defined with protein help. The reference file (`ref.Rds`, Zenodo record 4546839, ~53 MB) is downloaded once, checked against its md5 checksum, and cached as `objects/azimuth_pbmc_reference.rds`. Mapping uses Seurat only (`FindTransferAnchors` with the reference's own SCTransform model and protein-weighted PCA), so the heavy `Azimuth` R package is not needed. Monaco (below) is bulk RNA-seq of sorted cells; its cytotoxic γδ T profile is what attracted effector CD8 T cells in UCSD.

Fetch both references on a login node before the first run:

```bash
bash src/masters_project/bash/r_analysis_commands.sh references
```

`--no_azimuth` runs without it (Monaco + markers only). If the mapping fails, the script logs why and carries on without it.

| Method | Source | Notes |
| --- | --- | --- |
| Marker-set scores (UCell) | Published markers: lineage markers from Hao et al. 2021 (*Cell* 184:3573, Azimuth PBMC); subtype and state markers (naive, Treg, MAIT, γδ T, cytotoxic, CD56bright NK, naive/memory/atypical B, classical/non-classical monocytes, proliferating, interferon-stimulated genes) | Defined at the top of the script (`l1_sets`, `l2_sets`); edit them there |
| SingleR | Monaco et al. 2019 (*Cell Rep* 26:1627): bulk RNA-seq of 29 FACS-sorted immune populations from human PBMC, via `celldex::MonacoImmuneData()` | Downloaded once and cached as `objects/monaco_immune_reference.rds` (`--monaco_rds` to reuse a copy) |
| Label transfer (optional) | Any annotated Seurat reference via `--ref_rds` and `--ref_label_col`, e.g. the Hao 2021 multimodal PBMC atlas | Off unless you provide a reference |

### How labels are assigned

- **Level 1 (`celltype_l1`, lineage):** each cluster gets a weighted vote: Azimuth 1.5, markers 1, SingleR/Monaco 1. Azimuth wins any split vote, but two other methods agreeing outvote it. Clusters where the methods disagree are marked `REVIEW` in `cluster_l1_evidence.csv`. Two tie-break rules:
  - **Platelets and erythrocytes** come from marker scores, because Monaco has no reference for them. The marker call only wins outright when it is clear-cut (`marker_margin` ≥ 0.25). A weak platelet signal usually means platelets stuck to other cells.
  - **Marker vs SingleR ties** go to SingleR when the marker call is weak (`marker_margin` < 0.1) and SingleR agrees on ≥ 50% of the cluster's cells. Otherwise the marker call wins.
- **CD34⁺ progenitors** have their own level-1 class (`Progenitor`). They are ~0.1% of PBMC and are kept, not dropped.
- **Level 2 (`celltype_l2`, subtype):** each lineage with ≥ 30 cells is re-clustered on the Harmony embedding (`--sub_resolution`, default 0.8; fewer neighbours for small lineages). Each sub-cluster is named by its **Azimuth level-2 majority** (column `label_source` in `subcluster_l2_evidence.csv`), with these adjustments:
  - **Monaco refines Azimuth where it is finer and agrees:** Azimuth "Memory B" → Monaco switched / non-switched memory B; "gd T" → Vδ2 / non-Vδ2 γδ T; "Effector memory CD8 T" → terminal effector CD8 T.
  - **Naive vs central memory:** if Azimuth says central memory but Monaco calls ≥ 50% of the sub-cluster naive, naive is used. In a CITE-seq test, Azimuth's "CD4 TCM" cells were a naive/memory mix by protein (CD45RA ≈ CD45RO), while Monaco's naive cells were CD45RA-high, CD45RO-low.
  - **γδ T needs TRDC:** a γδ T label (from either reference) needs TRDC detected in ≥ 30% of the sub-cluster's cells.
  - Without Azimuth, the SingleR (Monaco) fine-label majority names the sub-cluster, as before:
  - Monaco's Th1/Th2/Th17 labels come from sorted bulk samples and cannot be told apart in single-cell data, so they become **"Memory CD4 T"**.
  - Monaco's "Exhausted B cells" become **"Atypical B (FCRL5+)"**, the term used in HIV literature, also called age-associated or tissue-like memory B cells.
  - Sub-clusters with a high proliferation score get **"(proliferating)"** appended.
- **L1 is refined from L2.** A small population (pDC, cDC, γδ T) can be outvoted inside a larger cluster at level 1 but separate cleanly at level 2. If a sub-cluster's SingleR majority (≥ 50%) belongs to another lineage, it is moved there. The log lists every move.
- **`isg_high`** flags cells in the top 5% of the interferon-stimulated gene score. It's a cell state found in many cell types, and relevant to viremia.
- **Removal:** clusters listed in `--remove_clusters` are dropped before annotation. Labels listed in `--drop_labels` (default `Platelet,Erythrocyte`) are dropped from the saved object.

### Outputs

| File | Use it to |
| --- | --- |
| `objects/<cohort>_annotated.rds` | Input for DE and SCENIC. Columns: `celltype_l1`, `celltype_l2`, `isg_high`, `singler_fine`, `singler_l1`, `subcluster`, the marker scores (`L1_*_UCell`, `L2_*_UCell`), and `ref_label` if used |
| `tables/annotation/<cohort>_cluster_l1_evidence.csv` | **Check first.** Each method's call per cluster; `REVIEW` rows need a decision |
| `tables/annotation/<cohort>_subcluster_l2_evidence.csv` | Subtype calls, SingleR agreement (`singler_top_frac`) and moves between lineages |
| `tables/annotation/<cohort>_l1_vs_singler_per_cell.csv` | Per-cell agreement with SingleR |
| `tables/annotation/<cohort>_l2_vs_azimuth_per_cell.csv` | Per-cell Azimuth labels inside each final L2 label: how pure each label is |
| `figures/annotation/<cohort>_umap_azimuth.png` | Azimuth level-2 labels and prediction scores per cell |
| `tables/annotation/<cohort>_celltype_proportions.csv` | Cells and % per sample at L1 and L2, with condition, for composition analysis |
| `figures/annotation/<cohort>_umap_celltypes.png` | L1 and L2 on the UMAP |
| `figures/annotation/<cohort>_marker_set_heatmap.png` | Published marker-set scores per cluster |
| `figures/annotation/<cohort>_proportions_l2_by_condition.png` | Subtype proportions per sample by condition |
| `figures/annotation/*_umap_singler.png`, `*_umap_isg_score.png`, `*_dotplot_l1.png` | Supporting plots |

**What to check:** every `REVIEW` row; L2 labels with low `singler_top_frac` (< 0.4 means the reference match is weak, so confirm with markers); and any lineage moves that look surprising.

### Protein validation (when an ADT assay is present)

The labels above come from RNA, so protein is an **independent** check. Each label has expected surface phenotypes, based on standard flow-cytometry definitions, set in `protein_rules` in the script. For example:

- naive CD4 T = CD4⁺ CD45RA⁺ CD45RO⁻ CD8⁻
- Treg = CD4⁺ CD25⁺ CD127⁻
- MAIT = TCR Vα7.2⁺ CD161⁺
- atypical B = CD11c⁺ CD21⁻ (compared within B cells, so the pan-B marker CD19 is only checked at level 1)
- non-switched (IgM) memory B = CD27⁺ IgM⁺ (not IgD: naive B cells carry the most IgD)
- basophil = FcεRIα⁺ CD123⁺ HLA-DR⁻; progenitor = CD34⁺ CD117⁺
- non-classical monocyte = CD16⁺ CD14⁻

For each label and protein, the label's mean CLR expression is z-scored against the comparison labels. Level-1 labels are compared with all other labels. Level-2 labels are compared with the other labels **in the same lineage**: non-classical vs classical monocytes, naive CD4 vs other T cells. Otherwise any monocyte would look "CD14-high" next to lymphocytes. A "+" expects z > 0 and a "−" expects z < 0. Proteins not in the panel are skipped.

| File | Use it to |
| --- | --- |
| `tables/annotation/<cohort>_protein_validation_summary.csv` | **Check first.** Each label is `supported` (all checks pass), `partly supported` (≥ 50%) or `contradicted`, with the failing proteins listed |
| `tables/annotation/<cohort>_protein_validation_checks.csv` | Every individual check: protein, expected sign, mean CLR, z, comparison group |
| `figures/annotation/<cohort>_protein_validation.png` | Heatmap of the checks (✗ marks a check that failed) |
| `figures/annotation/<cohort>_protein_dotplot_l2.png` | Canonical proteins for every level-2 label |

A label can pass *on average* while still containing some wrong cells: a naive CD4 cluster with a few CD8⁺ cells still has higher mean CD4. Use the dot plot, or protein feature plots, to look for mixtures. A `partly supported` or `contradicted` label means look again: check the markers, or see whether the WNN clustering splits it.

**Annotating the WNN clusters:** run the script again with `--cluster_col wsnn_res.0.6` and a different `--cohort` (e.g. `flex_pbmc_wnn`) so the outputs don't overwrite the RNA-based ones. Protein then helped build the clusters, so its validation is no longer independent; the script notes this in the log. Level-2 sub-clustering still uses the RNA Harmony embedding.

## Step 4: Pseudobulk differential expression

```bash
bash src/masters_project/bash/r_analysis_commands.sh ucsd de
```

### Why pseudobulk

Cells from one person are not independent replicates. Testing single cells treats thousands of cells as replicates and produces many false positives (Squair et al. 2021). The script **sums the raw counts of all cells of one cell type in one sample** and tests those sums, so the person is the unit of replication (Crowell et al. 2020, muscat).

### What it does

1. **Pseudobulk:** sums the counts in `--assay` (default `RNA`, the ambient-corrected counts) per `--sample_col` × `--level` (default `celltype_l2`). "(proliferating)" sub-labels are merged into their base type unless `--keep_states` is given. The sums for **all** samples, including ones outside the contrast, are saved in `objects/<cohort>_pseudobulk_<level>.rds` for later use.
2. **Per cell type:** keeps samples with ≥ `--min_cells` cells (10). Tests the cell type only if each group has ≥ `--min_samples` samples (2). Genes are filtered with `edgeR::filterByExpr`.
3. **Tests**, with design `~ [covariates +] group` (`--method both` by default):
   - **DESeq2** Wald test. Fold changes are also shrunk with apeglm (`deseq2_log2FC_shrunk`): use those for ranking and plots, because shrinkage pulls noisy fold changes from low-count genes towards 0.
   - **edgeR** quasi-likelihood F-test.
   - `sig_both` marks genes with adjusted p < `--fdr` in both. **With 3 vs 3 samples, report `sig_both` genes as the main result.** In a test with 20 planted DE genes (3 vs 3), each method alone gave a few false positives or misses, but every `sig_both` gene was a planted one.
4. **Sample PCA per cell type:** with few samples, one unusual sample can drive the result. Check `sample_pca.png` before reading any gene list.

### Options to know

| Option | Use |
| --- | --- |
| `--contrast high,low` | Test level first, reference second. Positive log2FC = higher in the test group |
| `--level celltype_l1` | Lineage level: more cells per sample, more power, less resolution |
| `--covariates donor_id` | **Paired designs** (the same donor in both conditions, e.g. Flex v1 IFN-treated vs untreated). Also `sex`, `batch`, etc. The script stops if a covariate is not constant within a sample, and skips cell types where it is confounded with the group |
| `--sample_col` | The replicate unit. For sorted Flex data where one donor gives several samples (one per sorted population), keep `sample_id` but test within one sort population |
| `--assay RNA_uncorrected` | Sensitivity check for ambient RNA (see below) |
| `--exclude_genes '^MT-\|^RP[SL]'` | Leave out mitochondrial (`MT-`) and ribosomal (`RPS`/`RPL`) genes, e.g. if they dominate the results. The value is a regular expression; `\|` means "or" (type it without the backslash on the command line) |

**Ambient RNA matters here:** in UCSD, high-viral-load samples have more ambient contamination (5.7–6.1% vs 2.1–2.7%). Uncorrected ambient RNA (e.g. immunoglobulin or interferon transcripts from other cells) would look like DE in every cell type. The corrected counts are therefore the default. A gene that is "DE" in many unrelated cell types, especially one highly expressed in another cell type, is suspect.

### Outputs

Results go into `tables/de/<cohort>_<level>_<test>_vs_<ref>/` and `figures/de/<same>/`.

| File | Use it to |
| --- | --- |
| `summary.csv` | **Check first.** Per cell type: samples per group, cells, genes tested, DE counts per method and `both_sig`; or why it was skipped |
| `<celltype>.csv` | Full results: `baseMean`, `deseq2_log2FC`, `deseq2_log2FC_shrunk`, `deseq2_padj`, `edger_log2FC`, `edger_padj`, `sig_both` |
| `all_celltypes.csv` | All cell types in one table (for filtering or GSEA input) |
| `cells_per_sample.csv` | Cells behind every pseudobulk sample |
| `sample_pca.png` | Per-cell-type sample PCA: do samples separate by condition? Any outlier? |
| `volcano_<celltype>.png`, `de_counts.png` | Volcano plots (red = significant in both methods) and DE counts per cell type |

## Step 5: Gene annotation and gene-set enrichment

```bash
bash src/masters_project/bash/r_analysis_commands.sh ucsd genesets   # login node the first time (internet)
```

[`de_genesets.r`](de_genesets.r) takes a finished DE run (`--run`, the folder name under `tables/de/`) and answers two different questions.

**1. What is each gene?** Every tested gene gets its official symbol, full name, gene type, chromosome, cytoband, genomic position, Entrez and Ensembl IDs, and a function summary. Sources:

- `org.Hs.eg.db`: Bioconductor's offline copy of NCBI Gene (names, type, cytoband, IDs).
- MyGene.info: the NCBI/RefSeq summary paragraph and genomic position. Only gene symbols are sent.

Results are cached in `objects/gene_annotation_human.csv` and reused by later runs. Without internet the offline columns are still filled; genes that missed their summary are looked up again next time. `--no_mygene` skips the web look-up.

**2. What do the changes mean together?** `fgsea` (gene-set enrichment analysis) on **all** tested genes, ranked by the DESeq2 Wald statistic (log2FC / SE), so no significance cut-off is needed. With 3 vs 3 samples this is much more powerful than counting significant genes. Default gene sets come from MSigDB via `msigdbr`, cached in `objects/msigdb_human.rds` (change with `--collections`):
- Hallmark (50 well-defined processes, the best first look);
- Reactome pathways;
- GO Biological Process.

Two safeguards, both from a test with no true DE:

- **Ribosomal and mitochondrial genes are left out of the ranking** (`--keep_ribo` keeps them). The ~80 ribosomal genes move together, so a small per-sample shift in ribosomal content (cell size or quality) made dozens of translation gene sets "significant" in every cell type. Excluding them cut the false positives from ~226 to 14.
- **Cell types with fewer than 1,000 ranked genes are skipped** (`--min_genes`). Short rankings gave the remaining false positives.

Results still need judgement. Trust a gene set more if it is consistent across related cell types, and if its leading-edge genes (the genes driving it, listed in `gsea_results.csv`) make sense.

| File (in `tables/de/<run>/genesets/`) | Use it to |
| --- | --- |
| `de_significant_annotated.csv` | **The look-up table.** Genes significant in either method, with names, location and function |
| `de_annotated.csv` | All tested genes with annotation |
| `gsea_results.csv` | Every gene set × cell type: `NES` (> 0 = higher in the test group), `padj`, `leading_edge` |
| `gsea_summary.csv` | Number of significant gene sets per cell type and collection |
| `figures/.../genesets/gsea_hallmark.png`, `gsea_top_*.png` | NES across cell types; outlined dots are FDR < 0.05 |

## Steps to come

- **5. SCENIC:** regulon inference per cell type, probably with pySCENIC.

## Running on the HPC

Run scripts as SLURM jobs, not on the login node. Steps 1 and 2 are memory-hungry (SoupX, scDblFinder, SCTransform). Template:

```bash
sbatch -p highmem -c 8 --mem 64G -t 08:00:00 -J ucsd_qc \
  -o logs/%x_%j.out -e logs/%x_%j.err \
  --wrap "cd ~/projects/hiv_project && bash src/masters_project/bash/r_analysis_commands.sh ucsd qc"
```

The timestamped progress messages go to the `.err` file, because R's `message()` writes to stderr.

Copying results to a laptop: create the archive from the parent folder so the paths don't start with `tmp/`:

```bash
tar -czf clustering_ucsd.tar.gz -C /path/to/seurat figures/clustering tables/clustering
```

## Decisions log

A record of analysis decisions and why they were made. Add to it as you go.

| Date | Cohort | Decision | Reason |
| --- | --- | --- | --- |
| 2026-11-30 | UCSD | 3′ `mt_cut_floor` raised from 5 to 10 | A 5% floor removed 48–432 cells per sample sitting at 5–10% mito, likely monocytes and activated cells |
| 2026-11-30 | UCSD | 3′ `max_percent_hb` set to 5 | Erythrocytes with 25–68% haemoglobin passed QC |
| 2026-12-02 | Flex PBMC | Flex mito floor kept at 5% | Median mito is ~0.5% in fixed cells, so 5% is already ~10× the median; 91–92% of cells retained |
| 2026-12-02 | All | No integration across cohorts | UCSD (3′) and Flex PBMC are separate studies, analysed in parallel. Cross-sample integration is planned only for the Flex v1 data (GSE306664) |
| 2026-12-02 | UCSD | Clustering: SCTransform v2, Harmony on `sample_id`, 30 PCs, resolution 0.6 (22 clusters) | Before Harmony, samples formed their own islands; after, all clusters contain 6–7 samples |
| 2026-12-02 | UCSD | Remove cluster 18 (`--remove_clusters 18`); platelets (cluster 20) dropped by label | Cluster 18: markers mostly unnamed lncRNAs, low UMIs, highest mito. Cluster 20: platelets, not PBMC |
| 2026-12-03 | Flex PBMC | Clustering: defaults (Harmony on `sample_id`, 30 PCs, resolution 0.6, 23 clusters) | The 4 samples are ~25% of every cluster even before Harmony: no batch effect (aliquots of the same PBMC in one pool) |
| 2026-12-03 | Flex PBMC | Remove clusters 15 and 20 (`--remove_clusters 15,20`) | 15: stressed/dying T cells (top markers MT-ND*, highest mito, low UMIs). 20: 32 cells with low UMIs, ~30% decontX contamination and a mixed monocyte/T profile |
| 2026-12-03 | All | Added a Basophil marker set to annotation | Flex resolved a real basophil cluster (CPA3, HDC, GATA2, MS4A2, CLC) that the marker sets did not cover |
| 2026-12-03 | All | Annotation rules: weak NK marker set genes (GNLY, KLRD1) removed; weak marker calls lose ties to confident SingleR; Platelet call needs margin ≥ 0.25; new `Progenitor` class; small lineages (≥ 30 cells) are sub-clustered; CD19 dropped from B-subtype protein checks | UCSD clusters 0, 5 and 12 (~10,000 cells, SingleR: T 68-81%) were labelled NK on a marker margin of 0.02-0.04. Flex WNN cluster 22 (cDC1 + CD34⁺CD117⁺ progenitors + platelet RNA, SingleR "Progenitor") was labelled Platelet and dropped. CD19 does not separate B subtypes |
| 2026-12-03 | Flex PBMC | Also remove RNA cluster 17 (`--remove_clusters 15,17,20`); WNN run removes WNN cluster 12 | WNN cluster 12 = mito genes + non-specific antibody binding (CD235ab); it holds RNA 15 and 74 of the 79 cells of RNA 17 (low UMIs, unusual markers) |
| 2026-12-03 | UCSD | DE: pseudobulk per sample × cell type, DESeq2 + edgeR QL, contrast high vs low (3 vs 3), control left out; ambient-corrected counts | Only one control sample, so it cannot form a group. Pseudobulk avoids pseudoreplication. Two methods agreeing is the robustness check with n = 3. Ambient contamination is higher in high-VL samples, so uncorrected counts would create false DE |
| 2026-12-04 | All | Annotation: a "gd T" sub-cluster needs TRDC detected in ≥ 30% of its cells, else it takes SingleR's best non-gd label; protein rules for gd T (TCRαβ⁻) | UCSD had 8,593 "Non-Vd2 gd T" cells and only 114 effector memory CD8 T. Monaco's gd T profiles are cytotoxic and attract effector CD8 T cells. TRDC is detected in ~100% of gd T and ~90% of NK cells but ≤ 5% of αβ T cells; TRGC2 is not specific (~60% of CD8 and MAIT) |
| 2026-12-04 | All | Annotation: Azimuth PBMC reference added as the favoured evidence (L1 vote weight 1.5; names L2 sub-clusters), mapped with Seurat only; Monaco refines finer subsets; Monaco overrides Azimuth's central memory with naive when ≥ 50% naive | Single-cell, protein-defined labels avoid Monaco's bulk-profile errors (γδ T vs effector CD8). In CITE-seq tests every label was then supported by protein (9/9); Azimuth alone mislabelled naive CD4 T as TCM (CD45RA ≈ CD45RO) |
| 2026-12-04 | All | Gene-set analysis: fgsea on the DESeq2 Wald statistic; ribosomal/mitochondrial genes left out of the ranking; cell types with < 1,000 genes skipped | In a null test, ribosomal gene sets were nearly all the false positives (~226 → 14 after exclusion); short rankings gave the rest |
| 2026-12-03 | All (ADT) | Added protein normalisation, WNN joint clustering (`clustering.r`) and protein validation of RNA labels (`hierarchical_annotation.r`) | The user's own study will use antibody capture. The Flex PBMC panel has 184 features (~175 antibodies + 9 isotype controls), enough for protein to carry real weight. RNA-only clusters stay the default so validation is independent |
| 2026-12-02 | UCSD | DE contrast will be high vs low viral load (3 vs 3) | Only one control sample (SAMN16100341); a group of one cannot estimate donor variation |

UCSD points to remember for DE:

- Ambient contamination is higher in high-VL samples (5.7–6.1% vs 2.1–2.7%), so compare corrected and uncorrected pseudobulk counts.
- SAMN16100346 has the lowest depth and is the source of most plasmablasts (clusters 15/16).
- Cluster 5 (low UMIs, enriched in SAMN16100346) needs checking at annotation.

## Troubleshooting

| Problem | Cause | Fix |
| --- | --- | --- |
| `fatal error: zlib.h` / `ft2build.h` / `X11/X.h: No such file` during `uvr sync` | A system library's headers are missing from `r_env` | Install the matching conda-forge package (`zlib`, `freetype`, `xorg-xorgproto`, …) and make sure the Makevars `CPPFLAGS` includes `$CONDA_PREFIX/include/freetype2` etc. |
| `_XVector_stubs.c: No such file` | A prebuilt binary that doesn't match conda's R | Rebuild from source: `UVR_NO_BINARY=1 uvr sync` after `rm -rf .uvr/library` |
| `clang++: error: unsupported option '-fopenmp'` (Mac) | `~/.R/Makevars` forces Apple clang | Build with `R_MAKEVARS_USER` pointing at a Makevars that uses conda's clang |
| Segfault loading S4Vectors (Mac) | uvr binaries link to the broken CRAN R framework | Same as above: build from source with conda's compilers |
| `unable to find an inherited method for function 'first'` | Attaching Bioconductor packages masks dplyr verbs | Call those packages with `pkg::fun()` instead of `library(pkg)` (done in `hierarchical_annotation.r`) |
| arf opens the wrong R version | arf ignores `R_HOME` and prefers rig's default | `.r-uv-arf` passes `--r-home` explicitly |
| arf: `R library not found at: dlopen failed` | The static-pie arf binary cannot load `libR.so` | Use a glibc arf build (built with cargo from a conda `rust` env) |
| `Each 'sample_id' contains a single sort_population` | Sorted design with Harmony on samples | Rerun with `--batch_col pool_id` or `donor_id` |
| Extracted tarball lands in `./tmp/...` | The archive stored relative `tmp/` paths | Extract with `--strip-components=1`, or create the archive with `tar -C` |

## File layout

```text
src/masters_project/r/
├── README.md                    this file
├── qc_utils.r                   shared QC functions, log_msg(), save_plot()
├── data_cleaning_3prime.r       step 1a: QC for cellranger count (3′ / 5′)
├── data_cleaning_flex.r         step 1b: QC for cellranger multi (Flex)
├── clustering.r                 step 2: SCTransform, Harmony, clustering, markers
├── hierarchical_annotation.r    step 3: reference-backed L1/L2 annotation
├── de_pseudobulk.r              step 4: pseudobulk DE per cell type (DESeq2 + edgeR)
├── de_genesets.r                step 5: gene annotation + GSEA (fgsea, MSigDB)
├── data_cleaning.r              original stub (replaced by 1a/1b; can be deleted)
└── time_to_cd4_recovery.r       separate clinical figure, not part of this pipeline

<out_dir>/                       e.g. results/<cohort>/seurat
├── objects/    <cohort>_qc.rds, _clustered.rds, _annotated.rds, _pseudobulk_<level>.rds, azimuth_pbmc_reference.rds, monaco_immune_reference.rds
├── tables/     qc/, clustering/, annotation/, de/
└── figures/    qc/, clustering/, annotation/, de/
```
