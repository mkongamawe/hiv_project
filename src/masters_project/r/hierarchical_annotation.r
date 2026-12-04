#!/usr/bin/env Rscript
# =============================================================================
# hierarchical_annotation.r — reference-backed, two-level cell type annotation
#
# Input : <out_dir>/objects/<cohort>_clustered.rds   (from clustering.r)
# Output: <out_dir>/objects/<cohort>_annotated.rds   with celltype_l1, celltype_l2,
#                                                   isg_high and per-method labels
#         <out_dir>/tables/annotation/*.csv         evidence per cluster, agreement,
#                                                   cell-type proportions per sample
#         <out_dir>/figures/annotation/*.png
#
# Evidence used (each is independent, so disagreements are informative):
#   1. Azimuth human PBMC reference (Hao et al. 2021 Cell 184:3573): 36,433
#      single cells with 228 surface proteins measured on the same cells,
#      30 level-2 types. Mapped with Seurat (FindTransferAnchors on the
#      reference's own SCT model and protein-weighted PCA); the Azimuth
#      package is not needed. Downloaded once from Zenodo and cached.
#      FAVOURED: it is a single-cell reference with protein-defined labels.
#   2. SingleR against the Monaco et al. 2019 sorted-immune reference
#      (celldex::MonacoImmuneData, 29 PBMC populations, Cell Rep 26:1627).
#      Bulk RNA-seq of sorted cells: finer for some subsets (switched vs
#      non-switched memory B, Vd2 vs non-Vd2 gd T, terminal effector CD8).
#   3. UCell scores for published marker sets (lineage and subtype markers
#      from Hao 2021, plus HIV-relevant states: atypical B, ISG score).
#   4. Optional: label transfer from any other annotated Seurat reference
#      (--ref_rds, --ref_label_col).
#
# Level 1 (lineage): weighted vote per cluster (Azimuth 1.5, others 1), so
#   Azimuth breaks ties but two agreeing methods outvote it; disagreements
#   are listed for review.
# Level 2 (subtype): each lineage is re-clustered on the Harmony embedding;
#   each sub-cluster takes its Azimuth level-2 majority, refined by Monaco
#   where Monaco is finer, with marker checks (gd T needs TRDC; atypical B;
#   proliferating). Without Azimuth, Monaco names the sub-clusters.
#
# Fetch the references once on a node with internet:
#   uvr run src/masters_project/r/hierarchical_annotation.r -- \
#     --fetch_references --out_dir $RES
#
# Example:
#   uvr run src/masters_project/r/hierarchical_annotation.r -- \
#     --input   $RES/objects/ucsd_cohort_clustered.rds \
#     --cohort  ucsd_cohort --out_dir $RES \
#     --remove_clusters 18
# =============================================================================

suppressPackageStartupMessages(library(optparse))

script_dir <- local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f))) else getwd()
})
source(file.path(script_dir, "qc_utils.r")) # log_msg(), save_plot(), packages
# SingleR and UCell are called by namespace (SingleR::, UCell::) instead of
# attached: attaching them pulls in S4Vectors/IRanges, which mask dplyr verbs
# such as first() and desc().
for (pkg in c("SingleR", "UCell", "celldex")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Package '", pkg, "' is not installed (run uvr sync)")
}

opts <- parse_args(OptionParser(
  option_list = list(
    make_option(
      "--input",
      help = "Clustered Seurat object (<cohort>_clustered.rds) [required]"
    ),
    make_option(
      "--cohort",
      default = "cohort",
      help = "Cohort name, used in file names [%default]"
    ),
    make_option(
      "--out_dir",
      default = "results/seurat",
      help = "Output folder [%default]"
    ),
    make_option(
      "--cluster_col",
      default = NULL,
      help = "Cluster column to annotate (default: the one clustering.r chose)"
    ),
    make_option(
      "--remove_clusters",
      default = "",
      help = "Comma-separated clusters to drop before annotating (e.g. low-quality ones)"
    ),
    make_option(
      "--drop_labels",
      default = "Platelet,Erythrocyte",
      help = "L1 labels removed from the saved object [%default]; '' keeps all"
    ),
    make_option(
      "--monaco_rds",
      default = NULL,
      help = "Cached Monaco reference (.rds). Downloaded via celldex and cached if absent"
    ),
    make_option(
      "--azimuth_rds",
      default = NULL,
      help = "Cached Azimuth PBMC reference (.rds). Downloaded from Zenodo and cached if absent [<out_dir>/objects/azimuth_pbmc_reference.rds]"
    ),
    make_option(
      "--no_azimuth",
      action = "store_true",
      default = FALSE,
      help = "Do not use the Azimuth reference (Monaco + markers only)"
    ),
    make_option(
      "--fetch_references",
      action = "store_true",
      default = FALSE,
      help = "Only download/cache the Monaco and Azimuth references into <out_dir>/objects, then exit"
    ),
    make_option(
      "--ref_rds",
      default = NULL,
      help = "Optional annotated Seurat reference for label transfer"
    ),
    make_option(
      "--ref_label_col",
      default = "celltype.l1",
      help = "Label column in --ref_rds [%default]"
    ),
    make_option(
      "--sub_resolution",
      type = "double",
      default = 0.8,
      help = "Resolution for re-clustering within each lineage [%default]"
    ),
    make_option("--seed", type = "integer", default = 42)
  )
))
if (is.null(opts$input) && !opts$fetch_references) {
  stop("--input is required")
}
set.seed(opts$seed)

fig_dir <- file.path(opts$out_dir, "figures", "annotation")
tab_dir <- file.path(opts$out_dir, "tables", "annotation")
obj_dir <- file.path(opts$out_dir, "objects")
walk(
  c(fig_dir, tab_dir, obj_dir),
  dir.create,
  recursive = TRUE,
  showWarnings = FALSE
)
pfx <- function(name) paste0(opts$cohort, "_", name)

# -----------------------------------------------------------------------------
# Published marker sets
# -----------------------------------------------------------------------------
# Level 1 lineages (Hao 2021 / Azimuth PBMC level-1 markers, canonical genes).
l1_sets <- list(
  T = c("CD3E", "CD3D", "CD3G", "TRAC", "CD2", "LCK"),
  # GNLY and KLRD1 are left out: cytotoxic CD8 T cells express them too, so
  # they pulled effector CD8 T clusters towards NK (UCSD, 2026-12-03).
  NK = c("KLRF1", "NCR1", "NCAM1", "SH2D1B", "FCER1G", "KIR2DL4"),
  B = c("MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "PAX5"),
  Plasmablast = c("JCHAIN", "MZB1", "TNFRSF17", "XBP1", "PRDM1", "DERL3"),
  Monocyte = c("CD14", "LYZ", "S100A8", "S100A9", "FCN1", "CSF1R"),
  cDC = c("FCER1A", "CD1C", "CLEC10A", "CLEC9A"),
  pDC = c("LILRA4", "CLEC4C", "LRRC26", "SERPINF1", "IL3RA"),
  Basophil = c("CPA3", "MS4A2", "HDC", "GATA2", "CLC", "ENPP3"),
  # Circulating CD34+ stem/progenitor cells (~0.1% of PBMC).
  Progenitor = c("CD34", "SPINK2", "CRHBP", "PRSS57", "KIT"),
  Platelet = c("PPBP", "PF4", "GP9", "GP1BB", "ITGA2B", "TUBB1"),
  Erythrocyte = c("HBB", "HBA1", "HBA2", "ALAS2")
)
# Level 2 subtypes and cell states (used for evidence and overrides).
l2_sets <- list(
  Naive = c("CCR7", "SELL", "LEF1", "TCF7"),
  CD4 = c("CD4", "CD40LG"),
  CD8 = c("CD8A", "CD8B"),
  Treg = c("FOXP3", "IL2RA", "CTLA4", "IKZF2"),
  MAIT = c("SLC4A10", "KLRB1", "ZBTB16", "TRAV1-2"),
  gdT = c("TRDC", "TRGC1", "TRGC2", "TRDV2"),
  Cytotoxic = c("GZMB", "GZMH", "PRF1", "FGFBP2", "GNLY"),
  NK_bright = c("NCAM1", "XCL1", "XCL2", "SELL", "KLRC1"),
  B_naive = c("TCL1A", "IGHD", "FCER2", "IL4R"),
  B_memory = c("CD27", "AIM2", "TNFRSF13B"),
  B_atypical = c("FCRL5", "ITGAX", "TBX21", "SOX5", "ZEB2"),
  Mono_classical = c("CD14", "S100A8", "S100A12", "VCAN"),
  Mono_nonclass = c("FCGR3A", "CDKN1C", "MS4A7", "LST1"),
  Proliferating = c("MKI67", "TOP2A", "TYMS", "BIRC5", "TK1", "CENPF"),
  ISG = c("IFI44L", "IFIT1", "IFIT3", "MX1", "ISG15", "RSAD2", "OAS1")
)

# Monaco fine labels -> our level-1 lineages.
monaco_to_l1 <- function(x) {
  case_when(
    str_detect(x, "Plasmablast") ~ "Plasmablast",
    str_detect(x, "B cells") ~ "B",
    str_detect(x, "T cells|T regulatory|Th1|Th2|Th17|MAIT|gd T") ~ "T",
    str_detect(x, "Natural killer") ~ "NK",
    str_detect(x, "monocytes") ~ "Monocyte",
    str_detect(x, "Plasmacytoid") ~ "pDC",
    str_detect(x, "Myeloid dendritic") ~ "cDC",
    str_detect(x, "Progenitor") ~ "Progenitor",
    str_detect(x, "basophils") ~ "Basophil",
    str_detect(x, "neutrophils") ~ "Neutrophil",
    TRUE ~ NA_character_
  )
}
# Monaco fine labels -> tidier level-2 names.
tidy_l2 <- function(x) {
  recode(
    x,
    "Exhausted B cells" = "Atypical B (FCRL5+)",
    "Switched memory B cells" = "Switched memory B",
    "Non-switched memory B cells" = "Non-switched memory B",
    "Naive B cells" = "Naive B",
    "Natural killer cells" = "NK",
    "Low-density basophils" = "Basophil",
    "Plasmacytoid dendritic cells" = "pDC",
    "Myeloid dendritic cells" = "cDC",
    "Classical monocytes" = "Classical monocyte",
    "Intermediate monocytes" = "Intermediate monocyte",
    "Non classical monocytes" = "Non-classical monocyte",
    "T regulatory cells" = "Treg",
    "Follicular helper T cells" = "Tfh",
    # Monaco's Th subsets come from sorted bulk RNA-seq; single-cell profiles
    # can't reliably separate them, so they are reported as memory CD4 T.
    "Th1 cells" = "Memory CD4 T",
    "Th2 cells" = "Memory CD4 T",
    "Th17 cells" = "Memory CD4 T",
    "Th1/Th17 cells" = "Memory CD4 T",
    .default = str_replace(x, " cells$", "")
  )
}

# Azimuth level-2 labels -> our level-1 lineages.
azimuth_to_l1 <- function(x) {
  case_when(
    x %in% c("B naive", "B intermediate", "B memory") ~ "B",
    x == "Plasmablast" ~ "Plasmablast",
    x %in% c("CD14 Mono", "CD16 Mono") ~ "Monocyte",
    x %in% c("cDC1", "cDC2", "ASDC") ~ "cDC",
    x == "pDC" ~ "pDC",
    x %in% c("NK", "NK Proliferating", "NK_CD56bright", "ILC") ~ "NK",
    str_detect(x, "^CD4|^CD8") | x %in% c("Treg", "MAIT", "gdT", "dnT") ~ "T",
    x == "HSPC" ~ "Progenitor",
    x == "Platelet" ~ "Platelet",
    x == "Eryth" ~ "Erythrocyte",
    TRUE ~ NA_character_
  )
}
# Azimuth level-2 labels -> names used in this pipeline.
tidy_azimuth <- function(x) {
  recode(
    x,
    "B naive" = "Naive B", "B intermediate" = "Intermediate B", "B memory" = "Memory B",
    "CD14 Mono" = "Classical monocyte", "CD16 Mono" = "Non-classical monocyte",
    "CD4 Naive" = "Naive CD4 T", "CD4 TCM" = "Central memory CD4 T",
    "CD4 TEM" = "Effector memory CD4 T", "CD4 CTL" = "Cytotoxic CD4 T",
    "CD4 Proliferating" = "CD4 T (proliferating)",
    "CD8 Naive" = "Naive CD8 T", "CD8 TCM" = "Central memory CD8 T",
    "CD8 TEM" = "Effector memory CD8 T", "CD8 Proliferating" = "CD8 T (proliferating)",
    "gdT" = "gd T", "dnT" = "Double-negative T", "NK_CD56bright" = "CD56bright NK",
    "NK Proliferating" = "NK (proliferating)", "HSPC" = "Progenitor", "Eryth" = "Erythrocyte"
  )
}
# Where Monaco is finer than Azimuth and agrees on the broad type, its label
# is used: Azimuth label -> Monaco labels allowed to refine it.
monaco_refines <- list(
  "Memory B" = c("Switched memory B", "Non-switched memory B"),
  "gd T" = c("Vd2 gd T", "Non-Vd2 gd T"),
  "Effector memory CD8 T" = c("Terminal effector CD8 T")
)
# Naive vs central memory is Azimuth's weakest boundary in our data: in a
# CITE-seq test, Azimuth "CD4 TCM" cells had CD45RA = CD45RO (a naive/memory
# mix), while Monaco "Naive CD4 T" cells were CD45RA-high, CD45RO-low. Here
# Monaco overrides Azimuth when it calls >= 50% of the sub-cluster naive.
monaco_overrides <- list(
  "Central memory CD4 T" = "Naive CD4 T",
  "Central memory CD8 T" = "Naive CD8 T"
)

# --- Reference files (downloaded once, then read from the cache) -------------
get_monaco <- function(path) {
  if (file.exists(path)) return(readRDS(path))
  log_msg("Downloading Monaco reference via celldex (needs internet once)")
  monaco <- celldex::MonacoImmuneData()
  saveRDS(monaco, path)
  log_msg("Cached Monaco reference at ", path)
  monaco
}
# Azimuth human PBMC reference v1.0.0, Zenodo record 4546839 (ref.Rds only;
# the idx.annoy file is an optional speed-up and is not used). Written with
# an older Seurat: column names of its reductions are renamed to their keys
# so that Seurat 5/6 accepts the object.
azimuth_url <- "https://zenodo.org/api/records/4546839/files/ref.Rds/content"
azimuth_md5 <- "2027aced399227cf0154b92a1eaa9555"
fix_reduction_keys <- function(ref) {
  for (r in Reductions(ref)) {
    dr <- ref@reductions[[r]]
    k <- Key(dr)
    colnames(dr@cell.embeddings) <- paste0(k, seq_len(ncol(dr@cell.embeddings)))
    if (length(dr@feature.loadings)) {
      colnames(dr@feature.loadings) <- paste0(k, seq_len(ncol(dr@feature.loadings)))
    }
    ref@reductions[[r]] <- dr
  }
  ref
}
get_azimuth <- function(path) {
  if (!file.exists(path)) {
    log_msg("Downloading Azimuth PBMC reference from Zenodo (~53 MB, needs internet once)")
    tmp <- tempfile(fileext = ".Rds")
    old <- options(timeout = max(600, getOption("timeout")))
    on.exit(options(old), add = TRUE)
    download.file(azimuth_url, tmp, mode = "wb", quiet = TRUE)
    if (unname(tools::md5sum(tmp)) != azimuth_md5) stop("Azimuth reference download is corrupt (md5 mismatch)")
    ref <- fix_reduction_keys(readRDS(tmp))
    saveRDS(ref, path)
    unlink(tmp)
    log_msg("Cached Azimuth reference at ", path)
    return(ref)
  }
  fix_reduction_keys(readRDS(path))
}
monaco_path <- opts$monaco_rds %||% file.path(obj_dir, "monaco_immune_reference.rds")
azimuth_path <- opts$azimuth_rds %||% file.path(obj_dir, "azimuth_pbmc_reference.rds")
if (opts$fetch_references) {
  invisible(get_monaco(monaco_path))
  invisible(get_azimuth(azimuth_path))
  log_msg("References ready in ", obj_dir)
  quit(save = "no", status = 0)
}

# -----------------------------------------------------------------------------
# 1. Load
# -----------------------------------------------------------------------------
obj <- readRDS(opts$input)
cluster_col <- opts$cluster_col %||%
  obj@misc$clustering$cluster_col %||%
  "seurat_clusters"
batch_col <- obj@misc$clustering$batch_col %||% "sample_id"
if (!cluster_col %in% colnames(obj@meta.data)) {
  stop("Cluster column '", cluster_col, "' not found")
}
obj$cluster <- as.character(obj[[cluster_col, drop = TRUE]])
DefaultAssay(obj) <- "SCT"
log_msg(
  "Loaded ",
  ncol(obj),
  " cells, ",
  n_distinct(obj$cluster),
  " clusters (",
  cluster_col,
  ")"
)

drop_cl <- trimws(strsplit(opts$remove_clusters, ",")[[1]])
drop_cl <- drop_cl[nzchar(drop_cl)]
if (length(drop_cl)) {
  n_before <- ncol(obj)
  obj <- subset(obj, cells = colnames(obj)[!obj$cluster %in% drop_cl])
  log_msg(
    "Removed clusters ",
    toString(drop_cl),
    ": ",
    n_before - ncol(obj),
    " cells"
  )
}

# -----------------------------------------------------------------------------
# 2. Evidence A: UCell marker scores
# -----------------------------------------------------------------------------
keep_present <- function(sets) {
  sets <- map(sets, ~ intersect(.x, rownames(obj)))
  sets[lengths(sets) >= 2]
}
all_sets <- c(
  setNames(keep_present(l1_sets), paste0("L1_", names(keep_present(l1_sets)))),
  setNames(keep_present(l2_sets), paste0("L2_", names(keep_present(l2_sets))))
)
log_msg("UCell scoring ", length(all_sets), " published marker sets")
obj <- UCell::AddModuleScore_UCell(
  obj,
  features = all_sets,
  assay = "SCT",
  name = "_UCell",
  ncores = 1
)
# Sets with < 2 measured genes (small datasets, or a probe panel lacking them)
# are not scored; give them 0 so later steps can rely on every column.
expected_cols <- c(paste0("L1_", names(l1_sets), "_UCell"), paste0("L2_", names(l2_sets), "_UCell"))
missing_cols <- setdiff(expected_cols, colnames(obj@meta.data))
if (length(missing_cols)) {
  log_msg("Not scored (too few genes measured): ", toString(sub("_UCell$", "", missing_cols)))
  for (col in missing_cols) obj@meta.data[[col]] <- 0
}
score_cols <- expected_cols
l1_score_cols <- grep("^L1_", score_cols, value = TRUE)

cluster_scores <- obj@meta.data |>
  group_by(cluster) |>
  summarise(across(all_of(score_cols), mean), .groups = "drop")
marker_call <- cluster_scores |>
  pivot_longer(all_of(l1_score_cols), names_to = "set", values_to = "score") |>
  mutate(set = str_remove_all(set, "^L1_|_UCell$")) |>
  group_by(cluster) |>
  arrange(desc(score), .by_group = TRUE) |>
  summarise(
    marker_l1 = first(set),
    marker_score = first(score),
    marker_margin = first(score) - nth(score, 2),
    .groups = "drop"
  )

# -----------------------------------------------------------------------------
# 3. Evidence B: SingleR with Monaco 2019
# -----------------------------------------------------------------------------
monaco <- get_monaco(monaco_path)
log_msg("SingleR (Monaco fine labels) on ", ncol(obj), " cells")
expr <- GetAssayData(obj, assay = "SCT", layer = "data")
sr <- SingleR::SingleR(test = expr, ref = monaco, labels = monaco$label.fine)
obj$singler_fine <- sr$pruned.labels
obj$singler_l1 <- monaco_to_l1(obj$singler_fine)
# Best non-gamma-delta label per cell. Monaco's gd T profiles (sorted bulk
# RNA-seq) are strongly cytotoxic, so effector CD8 T cells often match them
# best when TRDC/TRGC are sparse. Used below when a "gd T" sub-cluster does
# not express gd TCR genes.
gd_ref <- grepl("gd T", colnames(sr$scores))
obj$singler_alt <- colnames(sr$scores)[!gd_ref][max.col(sr$scores[, !gd_ref, drop = FALSE], ties.method = "first")]
# TRDC (TCR delta constant) is the gd-specific gene: detected in nearly all
# gd T and NK cells but in <= 5% of alpha-beta T cells. TRGC1/2 are not
# specific (TRGC2 is detected in ~60% of CD8 and MAIT cells).
obj$trdc_detected <- if ("TRDC" %in% rownames(expr)) expr["TRDC", ] > 0 else NA
rm(expr)
invisible(gc(verbose = FALSE))

singler_call <- obj@meta.data |>
  filter(!is.na(singler_l1)) |>
  count(cluster, singler_l1) |>
  group_by(cluster) |>
  mutate(frac = n / sum(n)) |>
  slice_max(n, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(cluster, singler_l1, singler_frac = round(frac, 2))

# -----------------------------------------------------------------------------
# 3b. Evidence C: Azimuth PBMC reference (single-cell, protein-informed)
# -----------------------------------------------------------------------------
# The query's raw counts are normalised with the reference's own SCTransform
# model (recompute.residuals) and projected onto its protein-weighted PCA
# (refDR), as the Azimuth app does. Cells keep the predicted label and its
# score (0-1); levels 1-3 are transferred.
obj$azimuth_l1 <- NA_character_
obj$azimuth_l2 <- NA_character_
obj$azimuth_l3 <- NA_character_
obj$azimuth_l2_score <- NA_real_
has_azimuth <- FALSE
if (!opts$no_azimuth) {
  has_azimuth <- tryCatch({
    az_ref <- get_azimuth(azimuth_path)
    rna <- obj[["RNA"]]
    if (inherits(rna, "Assay5") && length(Layers(rna, search = "counts")) > 1) rna <- JoinLayers(rna)
    q <- CreateSeuratObject(counts = LayerData(rna, layer = "counts"))
    rm(rna)
    feats <- intersect(rownames(az_ref[["refAssay"]]), rownames(q))
    log_msg("Azimuth PBMC reference mapping on ", ncol(q), " cells (", length(feats), " of ",
            nrow(az_ref[["refAssay"]]), " reference genes measured)")
    if (length(feats) < 1000) stop("too few reference genes measured")
    anchors <- FindTransferAnchors(
      reference = az_ref, query = q, normalization.method = "SCT",
      reference.assay = "refAssay", reference.reduction = "refDR", dims = 1:50,
      recompute.residuals = TRUE, k.filter = NA, features = feats, verbose = FALSE
    )
    q <- TransferData(
      anchors,
      refdata = list(
        l1 = as.character(az_ref$celltype.l1),
        l2 = as.character(az_ref$celltype.l2),
        l3 = as.character(az_ref$celltype.l3)
      ),
      query = q, verbose = FALSE
    )
    cells <- colnames(obj)
    obj$azimuth_l1 <- q$predicted.l1[cells]
    obj$azimuth_l2 <- q$predicted.l2[cells]
    obj$azimuth_l3 <- q$predicted.l3[cells]
    obj$azimuth_l2_score <- q$predicted.l2.score[cells]
    rm(az_ref, anchors, q)
    invisible(gc(verbose = FALSE))
    log_msg("Azimuth: median level-2 prediction score ", round(median(obj$azimuth_l2_score), 2),
            "; ", round(100 * mean(obj$azimuth_l2_score < 0.5), 1), "% of cells < 0.5")
    TRUE
  }, error = function(e) {
    log_msg("Azimuth mapping skipped (", conditionMessage(e), "); using Monaco + markers")
    FALSE
  })
}
obj$azimuth_lineage <- azimuth_to_l1(obj$azimuth_l2)
azimuth_call <- obj@meta.data |>
  filter(!is.na(azimuth_lineage)) |>
  count(cluster, azimuth_lineage) |>
  group_by(cluster) |>
  mutate(frac = n / sum(n)) |>
  slice_max(n, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(cluster, azimuth_lineage, azimuth_frac = round(frac, 2))

# -----------------------------------------------------------------------------
# 4. Evidence D (optional): label transfer from a Seurat reference
# -----------------------------------------------------------------------------
ref_call <- NULL
if (!is.null(opts$ref_rds)) {
  log_msg(
    "Label transfer from ",
    basename(opts$ref_rds),
    " (",
    opts$ref_label_col,
    ")"
  )
  ref <- readRDS(opts$ref_rds)
  if (!opts$ref_label_col %in% colnames(ref@meta.data)) {
    stop("--ref_label_col not in reference")
  }
  norm <- if ("SCT" %in% Assays(ref)) "SCT" else "LogNormalize"
  anchors <- FindTransferAnchors(
    reference = ref,
    query = obj,
    normalization.method = norm,
    dims = 1:30,
    verbose = FALSE
  )
  pred <- TransferData(
    anchors,
    refdata = ref[[opts$ref_label_col, drop = TRUE]],
    dims = 1:30,
    verbose = FALSE
  )
  obj$ref_label <- pred$predicted.id
  obj$ref_score <- pred$prediction.score.max
  rm(ref, anchors)
  invisible(gc(verbose = FALSE))
  ref_call <- obj@meta.data |>
    count(cluster, ref_label) |>
    group_by(cluster) |>
    mutate(frac = n / sum(n)) |>
    slice_max(n, n = 1, with_ties = FALSE) |>
    ungroup() |>
    transmute(cluster, ref_label, ref_frac = round(frac, 2))
}

# -----------------------------------------------------------------------------
# 5. Level 1 consensus per cluster
# -----------------------------------------------------------------------------
cluster_sizes <- obj@meta.data |> count(cluster, name = "n_cells")
evidence <- cluster_sizes |>
  left_join(marker_call, by = "cluster") |>
  left_join(singler_call, by = "cluster") |>
  left_join(azimuth_call, by = "cluster")
if (!is.null(ref_call)) {
  evidence <- left_join(evidence, ref_call, by = "cluster")
}

# Weighted vote: Azimuth 1.5, every other method 1. Azimuth therefore wins
# any split vote, but two other methods agreeing outvote it.
# Monaco has no platelets/erythrocytes, so the
# marker call wins for those, but only when it is clear-cut (margin >= 0.25):
# a weak platelet signal is usually platelets stuck to other cells, and a
# mixed cluster of progenitors + cDC1 + platelet RNA was otherwise labelled
# Platelet and dropped (Flex WNN, 2026-12-03).
# Ties (marker vs SingleR) go to SingleR when the marker call is weak
# (margin < 0.1) and SingleR is confident (>= 50% of cells); otherwise to the
# marker call. Weak NK-vs-T marker calls had labelled effector CD8 T as NK.
not_in_monaco <- c("Platelet", "Erythrocyte")
vote_weight <- c(marker = 1, singler = 1, azimuth = 1.5, ref = 1)
strong_margin <- 0.25
weak_margin <- 0.1
evidence <- evidence |>
  rowwise() |>
  mutate(
    votes = list({
      v <- c(marker = marker_l1, singler = singler_l1, azimuth = azimuth_lineage,
             ref = if (!is.null(ref_call)) ref_label else NA)
      v[!is.na(v)]
    }),
    celltype_l1 = {
      tally <- tapply(vote_weight[names(votes)], votes, sum)
      top <- names(tally)[tally == max(tally)]
      singler_ok <- !is.na(singler_l1) && singler_frac >= 0.5 &&
        singler_l1 %in% top
      azimuth_ok <- !is.na(azimuth_lineage) && azimuth_frac >= 0.5 && azimuth_lineage %in% top
      if (marker_l1 %in% not_in_monaco && marker_margin >= strong_margin) {
        marker_l1
      } else if (length(top) == 1) {
        top
      } else if (azimuth_ok) {
        azimuth_lineage
      } else if (singler_ok &&
                 (marker_margin < weak_margin || marker_l1 %in% not_in_monaco)) {
        singler_l1
      } else if (marker_l1 %in% top) {
        marker_l1
      } else {
        top[1]
      }
    },
    agreement = if (length(unique(votes)) == 1) "all agree" else "REVIEW"
  ) |>
  ungroup() |>
  select(-votes) |>
  arrange(as.numeric(cluster))

write_csv(evidence, file.path(tab_dir, pfx("cluster_l1_evidence.csv")))
log_msg(
  "L1 calls: ",
  sum(evidence$agreement == "all agree"),
  " clusters agree, ",
  sum(evidence$agreement == "REVIEW"),
  " to review"
)
print(
  select(
    evidence,
    cluster,
    n_cells,
    marker_l1,
    singler_l1,
    singler_frac,
    azimuth_lineage,
    azimuth_frac,
    any_of("ref_label"),
    celltype_l1,
    agreement
  ),
  n = Inf,
  width = Inf
)

obj$celltype_l1 <- evidence$celltype_l1[match(obj$cluster, evidence$cluster)]

# -----------------------------------------------------------------------------
# 6. Level 2: re-cluster within each lineage
# -----------------------------------------------------------------------------
red <- if ("harmony" %in% Reductions(obj)) "harmony" else "pca"
ndims <- min(obj@misc$clustering$npcs %||% 30, ncol(Embeddings(obj, red)))
top_label <- function(x) {
  t <- table(x, useNA = "no")
  if (length(t)) names(t)[which.max(t)] else NA_character_
}
top_frac <- function(x) {
  t <- table(x, useNA = "no")
  if (length(t)) round(max(t) / sum(t), 2) else NA_real_
}
# A sub-cluster counts as proliferating when its mean score is well above
# the typical cell (cycling cells are a small minority of PBMC).
prolif_base <- median(obj$L2_Proliferating_UCell, na.rm = TRUE)
obj$subcluster <- NA_character_
obj$celltype_l2 <- NA_character_
l2_evidence <- list()

for (lin in sort(unique(obj$celltype_l1))) {
  cells <- colnames(obj)[obj$celltype_l1 == lin]
  sub <- subset(obj, cells = cells)
  # Small lineages (>= 30 cells) are re-clustered too, with fewer neighbours,
  # so that a small mixed cluster (e.g. progenitors + cDC1) can still be split.
  if (length(cells) >= 30) {
    sub <- FindNeighbors(
      sub,
      reduction = red,
      dims = seq_len(ndims),
      k.param = min(20, floor(length(cells) / 3)),
      graph.name = c("sub_nn", "sub_snn"),
      verbose = FALSE
    )
    sub <- FindClusters(
      sub,
      graph.name = "sub_snn",
      resolution = opts$sub_resolution,
      random.seed = opts$seed,
      verbose = FALSE
    )
    sc <- paste0(lin, "_", as.character(sub$seurat_clusters))
  } else {
    sc <- rep(paste0(lin, "_0"), length(cells))
  }
  names(sc) <- colnames(sub)

  md <- sub@meta.data |> mutate(subcluster = sc[rownames(sub@meta.data)])
  sub_ev <- md |>
    group_by(subcluster) |>
    summarise(
      n_cells = n(),
      singler_top = top_label(singler_fine),
      singler_top_frac = top_frac(singler_fine),
      singler_alt_top = top_label(singler_alt),
      azimuth_top = top_label(azimuth_l2),
      azimuth_top_frac = top_frac(azimuth_l2),
      azimuth_lineage_top = top_label(azimuth_lineage),
      azimuth_lineage_frac = top_frac(azimuth_lineage),
      trdc_frac = round(mean(trdc_detected), 2),
      across(all_of(grep("^L2_", score_cols, value = TRUE)), mean),
      .groups = "drop"
    )
  # Name sub-clusters: Azimuth level-2 majority (favoured: single-cell,
  # protein-defined labels), refined by Monaco where Monaco is finer and
  # agrees (monaco_refines); Monaco alone if Azimuth was not run.
  # gd T labels need TRDC detected in >= 30% of the sub-cluster's cells
  # (UCSD, 2026-12-04: 8,593 Monaco "Non-Vd2 gd T" cells were most likely
  # effector CD8 T); otherwise the next-best label is used. Skipped if the
  # panel has no TRDC. Then marker overrides (atypical B, proliferating).
  trdc_low <- function(frac) !is.na(frac) & frac < 0.3
  sub_ev <- sub_ev |>
    mutate(
      l2_monaco = tidy_l2(singler_top),
      monaco_gd_rejected = str_detect(coalesce(singler_top, ""), "gd T") & trdc_low(trdc_frac),
      l2_monaco = if_else(monaco_gd_rejected, tidy_l2(singler_alt_top), l2_monaco),
      l2_azimuth = tidy_azimuth(azimuth_top),
      azimuth_gd_rejected = coalesce(l2_azimuth == "gd T", FALSE) & trdc_low(trdc_frac),
      label_source = if_else(!is.na(l2_azimuth) & !azimuth_gd_rejected, "Azimuth", "Monaco"),
      l2 = if_else(label_source == "Azimuth", l2_azimuth, l2_monaco),
      refined = label_source == "Azimuth" & (
        map2_lgl(l2_azimuth, l2_monaco, ~ !is.na(.x) && .y %in% (monaco_refines[[.x]] %||% character())) |
          (map2_lgl(l2_azimuth, l2_monaco, ~ !is.na(.x) && .y %in% (monaco_overrides[[.x]] %||% character())) &
             coalesce(singler_top_frac, 0) >= 0.5)
      ),
      l2 = if_else(refined, l2_monaco, l2),
      label_source = if_else(refined, "Azimuth, refined by Monaco", label_source),
      gd_relabelled = monaco_gd_rejected | azimuth_gd_rejected,
      l2 = case_when(
        lin == "cDC" & l2 %in% c("cDC1", "cDC2", "ASDC") ~ l2,
        lin %in%
          c("Platelet", "Erythrocyte", "Plasmablast", "pDC", "cDC", "Progenitor") ~ lin,
        lin == "B" &
          L2_B_atypical_UCell == max(L2_B_atypical_UCell) &
          L2_B_atypical_UCell >
            1.5 * median(L2_B_atypical_UCell) ~ "Atypical B (FCRL5+)",
        is.na(l2) ~ paste(lin, "(unresolved)"),
        TRUE ~ l2
      ),
      prolif = L2_Proliferating_UCell > max(0.1, 4 * prolif_base),
      l2 = if_else(prolif & !str_detect(l2, "proliferating"), paste0(l2, " (proliferating)"), l2),
      lineage = lin
    )
  l2_evidence[[lin]] <- sub_ev
  obj$subcluster[match(names(sc), colnames(obj))] <- sc
  obj$celltype_l2[match(names(sc), colnames(obj))] <- sub_ev$l2[match(
    sc,
    sub_ev$subcluster
  )]
  log_msg(
    lin,
    ": ",
    length(cells),
    " cells -> ",
    nrow(sub_ev),
    " sub-clusters -> ",
    toString(unique(sub_ev$l2))
  )
}
l2_evidence <- bind_rows(l2_evidence) |> relocate(lineage, subcluster, l2)
gd_moves <- filter(l2_evidence, gd_relabelled)
if (nrow(gd_moves)) {
  log_msg("gd T label rejected (no gd TCR expression) for ", nrow(gd_moves), " sub-cluster(s), ",
          sum(gd_moves$n_cells), " cells: ",
          paste0(gd_moves$subcluster, " (TRDC in ", 100 * gd_moves$trdc_frac, "%) -> ", gd_moves$l2, collapse = ", "))
}

# Refine L1 from L2: a small population (e.g. pDC, cDC) can be outvoted inside
# a larger cluster at level 1 but separate cleanly once the lineage is
# re-clustered. When a sub-cluster's reference majority (>= 50%) belongs to
# another lineage, move it there so L1 and L2 stay consistent. The reference
# that named the sub-cluster decides (Azimuth when available).
l2_evidence <- l2_evidence |>
  mutate(
    singler_lineage = monaco_to_l1(singler_top),
    use_azimuth = str_starts(label_source, "Azimuth"),
    move_to = if_else(use_azimuth, azimuth_lineage_top, singler_lineage),
    move_frac = if_else(use_azimuth, azimuth_lineage_frac, singler_top_frac),
    celltype_l1_final = if_else(
      (use_azimuth | !lineage %in% not_in_monaco) & !is.na(move_to) &
        move_to != lineage & move_frac >= 0.5,
      move_to, lineage
    ),
    l1_moved = celltype_l1_final != lineage
  )
moved <- filter(l2_evidence, l1_moved)
if (nrow(moved)) {
  log_msg("Moved ", nrow(moved), " sub-cluster(s) to another lineage: ",
          paste0(moved$subcluster, " ", moved$lineage, "->", moved$celltype_l1_final,
                 collapse = ", "))
  idx <- match(obj$subcluster, l2_evidence$subcluster)
  obj$celltype_l1 <- l2_evidence$celltype_l1_final[idx]
}
write_csv(l2_evidence, file.path(tab_dir, pfx("subcluster_l2_evidence.csv")))

# Interferon-stimulated state, independent of cell type (high in viremia).
isg_cut <- quantile(obj$L2_ISG_UCell, 0.95, na.rm = TRUE)
obj$isg_high <- obj$L2_ISG_UCell > isg_cut

# Per-cell agreement between SingleR and the final lineage.
agree_tab <- obj@meta.data |>
  count(celltype_l1, singler_l1) |>
  group_by(celltype_l1) |>
  mutate(frac = round(n / sum(n), 3)) |>
  ungroup()
write_csv(agree_tab, file.path(tab_dir, pfx("l1_vs_singler_per_cell.csv")))
if (has_azimuth) {
  obj@meta.data |>
    count(celltype_l1, celltype_l2, azimuth_l2) |>
    group_by(celltype_l2) |>
    mutate(frac = round(n / sum(n), 3)) |>
    ungroup() |>
    arrange(celltype_l1, celltype_l2, desc(n)) |>
    write_csv(file.path(tab_dir, pfx("l2_vs_azimuth_per_cell.csv")))
  log_msg("Level-2 sub-clusters named by: ",
          paste(names(table(l2_evidence$label_source)), table(l2_evidence$label_source), sep = " = ", collapse = ", "))
}

# -----------------------------------------------------------------------------
# 7. Drop non-PBMC contaminants, proportions, plots
# -----------------------------------------------------------------------------
drop_l1 <- trimws(strsplit(opts$drop_labels, ",")[[1]])
drop_l1 <- drop_l1[nzchar(drop_l1)]
if (length(drop_l1) && any(obj$celltype_l1 %in% drop_l1)) {
  n0 <- ncol(obj)
  obj <- subset(obj, cells = colnames(obj)[!obj$celltype_l1 %in% drop_l1])
  log_msg("Dropped ", n0 - ncol(obj), " cells labelled ", toString(drop_l1))
}

group_cols <- intersect(
  c("sample_id", "donor_id", "condition", "sort_population"),
  colnames(obj@meta.data)
)
prop_tab <- function(level) {
  obj@meta.data |>
    count(
      across(all_of(group_cols)),
      celltype = .data[[level]],
      name = "n_cells"
    ) |>
    group_by(sample_id) |>
    mutate(pct = round(100 * n_cells / sum(n_cells), 2)) |>
    ungroup() |>
    mutate(level = level)
}
props <- bind_rows(prop_tab("celltype_l1"), prop_tab("celltype_l2"))
write_csv(props, file.path(tab_dir, pfx("celltype_proportions.csv")))

dim_lab <- function(group, title) {
  DimPlot(
    obj,
    reduction = "umap",
    group.by = group,
    label = TRUE,
    repel = TRUE,
    label.size = 3,
    raster = ncol(obj) > 1e5
  ) +
    labs(title = title)
}
save_plot(
  dim_lab("celltype_l1", "Level 1 (consensus)") +
    dim_lab("celltype_l2", "Level 2") +
    plot_layout(widths = c(1, 1.3)),
  fig_dir,
  pfx("umap_celltypes.png"),
  w = 22,
  h = 9
)
save_plot(
  DimPlot(
    obj,
    reduction = "umap",
    group.by = "singler_fine",
    label = TRUE,
    repel = TRUE,
    label.size = 2.5
  ) +
    labs(title = "SingleR (Monaco 2019) per cell") +
    NoLegend(),
  fig_dir,
  pfx("umap_singler.png"),
  w = 11,
  h = 9
)
if (has_azimuth) {
  save_plot(
    DimPlot(obj, reduction = "umap", group.by = "azimuth_l2", label = TRUE, repel = TRUE,
            label.size = 2.5) +
      labs(title = "Azimuth PBMC reference (Hao 2021), level 2, per cell") + NoLegend() |
      FeaturePlot(obj, "azimuth_l2_score") + labs(title = "Azimuth prediction score"),
    fig_dir, pfx("umap_azimuth.png"), w = 20, h = 9
  )
}
save_plot(
  FeaturePlot(obj, "L2_ISG_UCell", order = TRUE) +
    labs(title = "Interferon-stimulated gene score"),
  fig_dir,
  pfx("umap_isg_score.png"),
  w = 8,
  h = 7
)

# Marker evidence heatmap: mean UCell score per cluster.
hm <- cluster_scores |>
  filter(cluster %in% obj$cluster) |>
  pivot_longer(-cluster, names_to = "set", values_to = "score") |>
  mutate(
    set = str_remove(set, "_UCell$"),
    cluster = factor(
      cluster,
      levels = as.character(sort(as.numeric(unique(cluster))))
    )
  ) |>
  group_by(set) |>
  mutate(z = as.numeric(scale(score))) |>
  ungroup()
p_hm <- ggplot(hm, aes(cluster, set, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B") +
  labs(
    title = "Published marker-set scores per cluster (z-scored)",
    x = "Cluster",
    y = NULL
  ) +
  theme_minimal(base_size = 10)
save_plot(p_hm, fig_dir, pfx("marker_set_heatmap.png"), w = 12, h = 8)

l1_genes <- map(l1_sets, ~ head(intersect(.x, rownames(obj)), 3))
l1_genes <- l1_genes[
  names(l1_genes) %in% unique(obj$celltype_l1) & lengths(l1_genes) > 0
]
save_plot(
  DotPlot(obj, features = l1_genes, group.by = "celltype_l1") + RotatedAxis(),
  fig_dir,
  pfx("dotplot_l1.png"),
  w = 14,
  h = 5
)

if ("condition" %in% group_cols) {
  p_prop <- props |>
    filter(level == "celltype_l2") |>
    ggplot(aes(condition, pct, colour = condition)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.5) +
    facet_wrap(~celltype, scales = "free_y") +
    labs(
      y = "% of sample",
      x = NULL,
      title = "Level-2 cell type proportions per sample"
    ) +
    theme_bw(base_size = 9) +
    theme(legend.position = "none")
  save_plot(
    p_prop,
    fig_dir,
    pfx("proportions_l2_by_condition.png"),
    w = 16,
    h = 12
  )
}

# -----------------------------------------------------------------------------
# 7b. Protein (ADT) validation of the RNA-based labels
# -----------------------------------------------------------------------------
# Independent check: the labels come from RNA, so protein can confirm or
# contradict them. Each label has expected surface phenotypes (standard
# flow-cytometry definitions). For every label/protein pair, the label's mean
# CLR expression is z-scored against the other labels at the same level;
# "+" expects z > 0, "-" expects z < 0. Only proteins in the panel are used.
# If clusters were built with WNN (protein in the clustering), this is no
# longer independent: annotate the RNA-only clusters for validation.
protein_rules <- list(
  # level 1
  "^T$" = c(CD3 = "+"),
  "^B$" = c(CD19 = "+", CD3 = "-"),
  "^NK$" = c(CD56 = "+", CD3 = "-"),
  "^Monocyte$" = c(CD14 = "+", CD3 = "-"),
  "^pDC$" = c(CD123 = "+", CD303 = "+"),
  "^cDC$" = c(CD1c = "+", `HLA-DR` = "+"),
  "^Plasmablast$" = c(CD38 = "+", CD20 = "-"),
  "^Basophil$" = c(FceRIa = "+", CD123 = "+", `HLA-DR` = "-"),
  "^Progenitor$" = c(CD34 = "+", CD117 = "+"),
  # level 2. Pan-lineage markers (CD19 for B) are left out here: subtypes are
  # compared within their lineage, where every cell carries them.
  "^Naive CD4" = c(CD4 = "+", CD45RA = "+", CD45RO = "-", CD8 = "-"),
  "^Memory CD4|^Tfh|(Central|Effector) memory CD4" = c(CD4 = "+", CD45RO = "+", CD8 = "-"),
  "^Cytotoxic CD4" = c(CD4 = "+", CD8 = "-"),
  "^gd T$" = c(`TCR-AB` = "-"),
  "^Double-negative T" = c(CD4 = "-", CD8 = "-"),
  "^CD56bright NK" = c(CD56 = "+", CD16 = "-"),
  "^Memory B" = c(CD27 = "+"),
  "^cDC1" = c(CD141 = "+"),
  "^cDC2" = c(CD1c = "+"),
  "^Treg" = c(CD4 = "+", CD25 = "+", CD127 = "-"),
  "^Naive CD8" = c(CD8 = "+", CD45RA = "+", CD45RO = "-", CD4 = "-"),
  "(Central|Effector) memory CD8" = c(CD8 = "+", CD45RO = "+", CD4 = "-"),
  "Terminal effector CD8" = c(CD8 = "+", CD45RA = "+", CD4 = "-"),
  "^MAIT" = c(`TCR-Va7.2` = "+", CD161 = "+"),
  "^Vd2 gd T" = c(`TCR-Vd2` = "+", `TCR-AB` = "-"),
  "^Non-Vd2 gd T" = c(`TCR-Vd2` = "-", `TCR-AB` = "-"),
  "^Naive B" = c(IgD = "+", CD27 = "-"),
  "^Switched memory B" = c(CD27 = "+", IgD = "-"),
  # IgM memory B cells are IgM-high, IgD-low; naive B cells have the most IgD,
  # so IgD alone cannot separate them within B cells.
  "^Non-switched memory B" = c(CD27 = "+", IgM = "+"),
  "^Atypical B" = c(CD11c = "+", CD21 = "-"),
  "^Classical monocyte" = c(CD14 = "+", CD16 = "-"),
  "^Non-classical monocyte" = c(CD16 = "+", CD14 = "-"),
  "^Intermediate monocyte" = c(CD14 = "+", CD16 = "+")
)

protein_check <- function(level) {
  labels <- obj@meta.data[[level]]
  base <- sub(" \\(proliferating\\)$", "", labels)
  grp_n <- table(base)
  keep_grp <- names(grp_n)[grp_n >= 10]
  adt_feats <- rownames(obj[["ADT"]])
  adt_data <- LayerData(obj, assay = "ADT", layer = "data")
  # Level-2 subtypes are compared within their lineage (non-classical vs
  # classical monocytes, naive CD4 vs other T), otherwise e.g. any monocyte
  # looks "CD14-high" next to lymphocytes. Level 1 is compared across all.
  lineage_of <- if (level == "celltype_l2") {
    obj@meta.data |>
      mutate(base = sub(" \\(proliferating\\)$", "", .data[[level]])) |>
      count(base, celltype_l1) |> group_by(base) |> slice_max(n, n = 1, with_ties = FALSE) |>
      ungroup() |> (\(d) setNames(d$celltype_l1, d$base))()
  } else NULL
  rows <- list()
  for (pat in names(protein_rules)) {
    hit_labels <- keep_grp[grepl(pat, keep_grp)]
    for (lab in hit_labels) {
      comp <- keep_grp
      compared_with <- "all labels"
      if (!is.null(lineage_of)) {
        same <- keep_grp[lineage_of[keep_grp] == lineage_of[[lab]]]
        if (length(same) >= 2) {
          comp <- same
          compared_with <- paste("other", lineage_of[[lab]], "labels")
        }
      }
      for (prot in names(protein_rules[[pat]])) {
        feat <- find_adt(adt_feats, prot)
        if (is.na(feat)) next
        sel <- base %in% comp
        means <- tapply(adt_data[feat, sel], base[sel], mean)
        s <- sd(means)
        z <- if (is.na(s) || s == 0) 0 else (means[[lab]] - mean(means)) / s
        expected <- protein_rules[[pat]][[prot]]
        rows[[length(rows) + 1]] <- tibble(
          level = level, label = lab, n_cells = as.integer(grp_n[[lab]]), protein = prot,
          adt_feature = feat, expected = expected, compared_with = compared_with,
          mean_clr = round(means[[lab]], 3),
          z = round(z, 2), consistent = if (expected == "+") z > 0 else z < 0
        )
      }
    }
  }
  bind_rows(rows)
}

if ("ADT" %in% Assays(obj)) {
  obj <- normalize_adt(obj)
  if (!is.null(obj@misc$clustering$wnn) && grepl("^wsnn", cluster_col)) {
    log_msg("Note: annotating WNN clusters, so protein validation is not independent")
  }
  checks <- bind_rows(protein_check("celltype_l1"), protein_check("celltype_l2")) |> distinct()
  if (nrow(checks)) {
    verdicts <- checks |>
      group_by(level, label, n_cells) |>
      summarise(n_checks = n(), n_consistent = sum(consistent),
                failed = paste(protein[!consistent], collapse = ";"), .groups = "drop") |>
      mutate(verdict = case_when(
        n_consistent == n_checks ~ "supported",
        n_consistent / n_checks >= 0.5 ~ "partly supported",
        TRUE ~ "contradicted"
      ))
    write_csv(checks, file.path(tab_dir, pfx("protein_validation_checks.csv")))
    write_csv(verdicts, file.path(tab_dir, pfx("protein_validation_summary.csv")))
    log_msg("Protein validation: ", sum(verdicts$verdict == "supported"), " supported, ",
            sum(verdicts$verdict == "partly supported"), " partly, ",
            sum(verdicts$verdict == "contradicted"), " contradicted (of ", nrow(verdicts), " labels)")
    print(select(verdicts, level, label, n_checks, n_consistent, verdict, failed), n = Inf)

    p_val <- ggplot(checks, aes(protein, label, fill = z)) +
      geom_tile(colour = "white") +
      geom_text(aes(label = paste0(expected, if_else(consistent, "", " ✗"))), size = 3) +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B") +
      facet_grid(level ~ ., scales = "free_y", space = "free_y") +
      labs(title = "Protein check of RNA-based labels",
           subtitle = "Fill: z-scored mean CLR vs other labels. Text: expected sign; ✗ = not as expected",
           x = NULL, y = NULL) +
      theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    save_plot(p_val, fig_dir, pfx("protein_validation.png"), w = 12, h = 9)
  }

  canon_prot <- c("CD3", "CD4", "CD8", "CD45RA", "CD45RO", "CD197", "CD127", "CD25", "CD161",
                  "TCR-Va7.2", "TCR-Vd2", "CD56", "CD16", "CD14", "CD19", "CD20", "CD27",
                  "IgD", "CD21", "CD11c", "CD38", "CD123", "CD303", "CD1c", "HLA-DR")
  canon_adt <- unique(na.omit(map_chr(canon_prot, ~ find_adt(rownames(obj[["ADT"]]), .x))))
  if (length(canon_adt)) {
    save_plot(DotPlot(obj, assay = "ADT", features = canon_adt, group.by = "celltype_l2") +
                RotatedAxis() + labs(title = "Canonical proteins (CLR) by level-2 label"),
              fig_dir, pfx("protein_dotplot_l2.png"), w = max(10, 0.4 * length(canon_adt) + 5), h = 8)
  }
}

# -----------------------------------------------------------------------------
# 8. Save
# -----------------------------------------------------------------------------
Idents(obj) <- "celltype_l2"
obj@misc$annotation <- list(
  cluster_col = cluster_col,
  removed_clusters = drop_cl,
  dropped_labels = drop_l1,
  reference = c(
    if (has_azimuth) "Azimuth human PBMC v1.0.0 (Hao et al. 2021; Zenodo 4546839)",
    "celldex::MonacoImmuneData (Monaco et al. 2019)"
  ),
  transfer_ref = opts$ref_rds,
  sub_resolution = opts$sub_resolution,
  isg_cutoff_q95 = unname(isg_cut),
  date = as.character(Sys.Date())
)
obj_path <- file.path(obj_dir, pfx("annotated.rds"))
saveRDS(obj, obj_path)
log_msg(
  "Saved ",
  ncol(obj),
  " cells; L1: ",
  n_distinct(obj$celltype_l1),
  " types, L2: ",
  n_distinct(obj$celltype_l2),
  " types -> ",
  obj_path
)
writeLines(
  capture.output(sessionInfo()),
  file.path(tab_dir, pfx("sessionInfo.txt"))
)
