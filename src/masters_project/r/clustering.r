#!/usr/bin/env Rscript
# =============================================================================
# clustering.r — normalisation, dimension reduction, Harmony and clustering
#                for one cohort (the output of data_cleaning_*.r)
#
# Input : <out_dir>/objects/<cohort>_qc.rds
# Output: <out_dir>/objects/<cohort>_clustered.rds
#         <out_dir>/tables/clustering/*.csv     markers, cluster sizes, composition
#         <out_dir>/figures/clustering/*.png    elbow, clustree, UMAP/t-SNE, QC by cluster
#
# Steps:
#   1. SCTransform v2 per sample (RNA layers split by --batch_col), so each
#      sample's sequencing depth is modelled separately.
#   2. Variable features, minus ribosomal / mitochondrial / haemoglobin genes,
#      so those don't drive the PCs.
#   3. PCA (+ elbow plot) and Harmony on --batch_col. Harmony only changes the
#      embedding used for UMAP/clustering; counts are untouched, so pseudobulk
#      DE later is not affected by the correction.
#   4. Neighbours + Louvain clustering at several resolutions (+ clustree).
#   5. UMAP and t-SNE on Harmony, plus an uncorrected UMAP for comparison.
#   6. Markers (presto-backed Wilcoxon) at --resolution, QC metrics per
#      cluster, canonical PBMC marker dot plot.
#
# Example (UCSD cohort):
#   uvr run src/masters_project/r/clustering.r -- \
#     --input   $RES/seurat/objects/ucsd_cohort_qc.rds \
#     --cohort  ucsd_cohort \
#     --out_dir $RES/seurat
# =============================================================================

suppressPackageStartupMessages(library(optparse))

script_dir <- local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f))) else getwd()
})
source(file.path(script_dir, "qc_utils.r")) # log_msg(), save_plot(), packages
suppressPackageStartupMessages({
  library(harmony)
  library(clustree)
})

opts <- parse_args(OptionParser(
  option_list = list(
    make_option(
      "--input",
      help = "QC'd Seurat object (<cohort>_qc.rds) [required]"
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
      "--batch_col",
      default = "sample_id",
      help = "Metadata column Harmony corrects for [%default]"
    ),
    make_option(
      "--nfeatures",
      type = "integer",
      default = 3000,
      help = "Variable features for SCTransform [%default]"
    ),
    make_option(
      "--npcs",
      type = "integer",
      default = 30,
      help = "PCs / Harmony dims used downstream [%default]"
    ),
    make_option(
      "--resolutions",
      default = "0.2,0.4,0.6,0.8,1.0,1.2",
      help = "Clustering resolutions to compute [%default]"
    ),
    make_option(
      "--resolution",
      type = "double",
      default = 0.6,
      help = "Resolution used for markers and the default identity [%default]"
    ),
    make_option(
      "--regress_mt",
      action = "store_true",
      default = FALSE,
      help = "Regress percent_mt in SCTransform (off by default)"
    ),
    make_option(
      "--no_tsne",
      action = "store_true",
      default = FALSE,
      help = "Skip t-SNE"
    ),
    make_option("--seed", type = "integer", default = 42)
  )
))
if (is.null(opts$input)) {
  stop("--input is required")
}

set.seed(opts$seed)
options(future.globals.maxSize = 16 * 1024^3)

fig_dir <- file.path(opts$out_dir, "figures", "clustering")
tab_dir <- file.path(opts$out_dir, "tables", "clustering")
obj_dir <- file.path(opts$out_dir, "objects")
walk(
  c(fig_dir, tab_dir, obj_dir),
  dir.create,
  recursive = TRUE,
  showWarnings = FALSE
)
pfx <- function(name) paste0(opts$cohort, "_", name)

resolutions <- sort(unique(c(
  as.numeric(strsplit(opts$resolutions, ",")[[1]]),
  opts$resolution
)))
graph_name <- "SCT_snn"
cluster_col <- paste0(graph_name, "_res.", opts$resolution)
dims <- seq_len(opts$npcs)

# -----------------------------------------------------------------------------
# 1. Load and normalise
# -----------------------------------------------------------------------------
obj <- readRDS(opts$input)
if (!opts$batch_col %in% colnames(obj@meta.data)) {
  stop("--batch_col '", opts$batch_col, "' not in metadata")
}
log_msg(
  "Loaded ",
  ncol(obj),
  " cells x ",
  nrow(obj),
  " genes; ",
  n_distinct(obj[[opts$batch_col, drop = TRUE]]),
  " batches (",
  opts$batch_col,
  ")"
)

# Sorted designs: if every batch holds a single sort_population (one sample =
# only T cells, only monocytes, ...), Harmony would treat cell type as batch
# and pull the populations together. Use a batch that spans populations
# instead (pool_id for multiplexed Flex, or donor_id).
if ("sort_population" %in% colnames(obj@meta.data)) {
  pops_per_batch <- obj@meta.data |>
    distinct(.data[[opts$batch_col]], sort_population) |>
    count(.data[[opts$batch_col]])
  n_pops <- n_distinct(obj$sort_population)
  if (n_pops > 1 && all(pops_per_batch$n == 1)) {
    msg <- paste0(
      "Each '",
      opts$batch_col,
      "' contains a single sort_population, so Harmony ",
      "would merge the sorted populations. Rerun with a batch that spans ",
      "populations, e.g. --batch_col pool_id or --batch_col donor_id."
    )
    stop(msg)
  }
}

DefaultAssay(obj) <- "RNA"
# Uncorrected counts are only needed for pseudobulk later; drop them here to
# keep this object small (they stay in the _qc.rds).
for (a in setdiff(Assays(obj), c("RNA", "ADT"))) {
  obj[[a]] <- NULL
}
obj[["RNA"]] <- split(obj[["RNA"]], f = obj[[opts$batch_col, drop = TRUE]])

log_msg(
  "SCTransform v2 per ",
  opts$batch_col,
  if (opts$regress_mt) " (regressing percent_mt)"
)
obj <- SCTransform(
  obj,
  vst.flavor = "v2",
  variable.features.n = opts$nfeatures,
  vars.to.regress = if (opts$regress_mt) "percent_mt" else NULL,
  seed.use = opts$seed,
  verbose = FALSE
)

# Keep housekeeping-type genes out of the PCA.
exclude_pat <- "^(RP[SL]\\d|MT-|HB[ABDEGMQZ]\\d*$)"
vf <- VariableFeatures(obj)
dropped <- grep(exclude_pat, vf, value = TRUE)
VariableFeatures(obj) <- setdiff(vf, dropped)
log_msg(
  "Variable features: ",
  length(VariableFeatures(obj)),
  " (",
  length(dropped),
  " ribosomal/mito/haemoglobin genes removed)"
)

# -----------------------------------------------------------------------------
# 2. PCA, uncorrected UMAP, Harmony
# -----------------------------------------------------------------------------
obj <- RunPCA(obj, npcs = 50, verbose = FALSE, seed.use = opts$seed)
save_plot(
  ElbowPlot(obj, ndims = 50) +
    geom_vline(xintercept = opts$npcs, linetype = 2, colour = "red") +
    labs(title = paste0("Elbow plot (dashed = ", opts$npcs, " PCs used)")),
  fig_dir,
  pfx("elbow.png"),
  w = 7,
  h = 5
)

obj <- RunUMAP(
  obj,
  reduction = "pca",
  dims = dims,
  reduction.name = "umap_uncorrected",
  seed.use = opts$seed,
  verbose = FALSE
)

log_msg("Harmony on ", opts$batch_col)
obj <- RunHarmony(
  obj,
  group.by.vars = opts$batch_col,
  reduction.use = "pca",
  dims.use = dims,
  reduction.save = "harmony",
  verbose = FALSE
)

# -----------------------------------------------------------------------------
# 3. Clustering at several resolutions
# -----------------------------------------------------------------------------
obj <- FindNeighbors(
  obj,
  reduction = "harmony",
  dims = dims,
  graph.name = c("SCT_nn", graph_name),
  verbose = FALSE
)
for (r in resolutions) {
  obj <- FindClusters(
    obj,
    graph.name = graph_name,
    resolution = r,
    random.seed = opts$seed,
    verbose = FALSE
  )
}
res_cols <- paste0(graph_name, "_res.", resolutions)
n_clusters <- map_int(res_cols, ~ n_distinct(obj[[.x, drop = TRUE]]))
log_msg(
  "Clusters per resolution: ",
  paste0(resolutions, "=", n_clusters, collapse = ", ")
)
write_csv(
  tibble(resolution = resolutions, n_clusters = n_clusters),
  file.path(tab_dir, pfx("clusters_per_resolution.csv"))
)

p_tree <- clustree(obj, prefix = paste0(graph_name, "_res.")) +
  labs(title = "Cluster stability across resolutions")
save_plot(p_tree, fig_dir, pfx("clustree.png"), w = 10, h = 12)

Idents(obj) <- cluster_col
obj$seurat_clusters <- obj[[cluster_col, drop = TRUE]]

# -----------------------------------------------------------------------------
# 4. UMAP / t-SNE
# -----------------------------------------------------------------------------
obj <- RunUMAP(
  obj,
  reduction = "harmony",
  dims = dims,
  reduction.name = "umap",
  seed.use = opts$seed,
  verbose = FALSE
)
if (!opts$no_tsne) {
  obj <- RunTSNE(
    obj,
    reduction = "harmony",
    dims = dims,
    seed.use = opts$seed,
    check_duplicates = FALSE
  )
}

dim_by <- function(reduction, group, title, label = FALSE) {
  DimPlot(
    obj,
    reduction = reduction,
    group.by = group,
    label = label,
    repel = TRUE,
    raster = ncol(obj) > 1e5,
    shuffle = TRUE
  ) +
    labs(title = title) +
    theme(plot.title = element_text(size = 11))
}

# Before vs after Harmony: cells should mix by batch within cell types.
p_harm <- (dim_by("umap_uncorrected", opts$batch_col, "Before Harmony: batch") |
  dim_by("umap", opts$batch_col, "After Harmony: batch")) /
  (dim_by("umap_uncorrected", cluster_col, "Before Harmony: clusters", TRUE) |
    dim_by("umap", cluster_col, "After Harmony: clusters", TRUE))
save_plot(p_harm, fig_dir, pfx("umap_harmony_before_after.png"), w = 16, h = 13)

meta_groups <- intersect(
  c("condition", "sort_population", "donor_id", "pool_id"),
  colnames(obj@meta.data)
)
meta_groups <- meta_groups[map_lgl(
  meta_groups,
  ~ n_distinct(obj[[.x, drop = TRUE]]) > 1
)]
p_umap <- wrap_plots(
  c(
    list(dim_by("umap", cluster_col, paste("Clusters,", cluster_col), TRUE)),
    map(meta_groups, ~ dim_by("umap", .x, .x))
  ),
  ncol = 2
)
save_plot(
  p_umap,
  fig_dir,
  pfx("umap_overview.png"),
  w = 15,
  h = 6.5 * ceiling((1 + length(meta_groups)) / 2)
)

if (!opts$no_tsne) {
  save_plot(
    dim_by("tsne", cluster_col, paste("t-SNE,", cluster_col), TRUE),
    fig_dir,
    pfx("tsne_clusters.png"),
    w = 9,
    h = 7.5
  )
}

# Condition split: a cluster present in only one condition is worth a look.
if ("condition" %in% meta_groups) {
  save_plot(
    DimPlot(
      obj,
      reduction = "umap",
      split.by = "condition",
      group.by = cluster_col,
      label = TRUE,
      repel = TRUE,
      ncol = 3
    ) +
      NoLegend(),
    fig_dir,
    pfx("umap_by_condition.png"),
    w = 16,
    h = 6
  )
}

# -----------------------------------------------------------------------------
# 5. Cluster QC, composition, markers
# -----------------------------------------------------------------------------
qc_feats <- intersect(
  c(
    "nCount_RNA",
    "nFeature_RNA",
    "percent_mt",
    "percent_ribo",
    "doublet_score",
    "ambient_contamination"
  ),
  colnames(obj@meta.data)
)
# Skip metrics with no variation (e.g. percent_ribo is all 0 for Flex, whose
# probe set has no RPS/RPL genes).
qc_feats <- qc_feats[map_lgl(qc_feats, function(f) {
  v <- obj[[f, drop = TRUE]]
  sum(is.finite(v)) > 1 && sd(v, na.rm = TRUE) > 0
})]
p_qc <- VlnPlot(
  obj,
  features = qc_feats,
  group.by = cluster_col,
  pt.size = 0,
  ncol = 2,
  log = FALSE
) &
  theme(axis.title.x = element_blank())
save_plot(
  p_qc,
  fig_dir,
  pfx("qc_by_cluster.png"),
  w = 14,
  h = 3.5 * ceiling(length(qc_feats) / 2)
)

# Cells per cluster per batch / condition (also a quick check that no cluster
# is made of a single sample).
comp <- obj@meta.data |>
  count(
    cluster = .data[[cluster_col]],
    .data[[opts$batch_col]],
    name = "n_cells"
  ) |>
  group_by(.data[[opts$batch_col]]) |>
  mutate(pct_of_batch = round(100 * n_cells / sum(n_cells), 2)) |>
  ungroup()
write_csv(comp, file.path(tab_dir, pfx("cluster_composition.csv")))
p_comp <- ggplot(comp, aes(cluster, n_cells, fill = .data[[opts$batch_col]])) +
  geom_col(position = "fill") +
  labs(
    y = "Fraction of cluster",
    x = "Cluster",
    title = paste("Cluster make-up by", opts$batch_col)
  ) +
  theme_bw(base_size = 10)
save_plot(p_comp, fig_dir, pfx("cluster_composition.png"), w = 11, h = 5)

has_dbl <- "doublet_score" %in% colnames(obj@meta.data)
summary_tab <- obj@meta.data |>
  group_by(cluster = .data[[cluster_col]]) |>
  summarise(
    n_cells = n(),
    n_batches = n_distinct(.data[[opts$batch_col]]),
    max_batch_pct = round(100 * max(table(.data[[opts$batch_col]])) / n(), 1),
    median_counts = median(nCount_RNA),
    median_features = median(nFeature_RNA),
    median_percent_mt = median(percent_mt),
    median_doublet_score = if (has_dbl) {
      median(doublet_score, na.rm = TRUE)
    } else {
      NA_real_
    },
    .groups = "drop"
  )
write_csv(summary_tab, file.path(tab_dir, pfx("cluster_summary.csv")))

log_msg(
  "Markers for ",
  n_distinct(Idents(obj)),
  " clusters (",
  cluster_col,
  ")"
)
obj <- PrepSCTFindMarkers(obj, verbose = FALSE)
markers <- FindAllMarkers(
  obj,
  assay = "SCT",
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  verbose = FALSE
) |>
  as_tibble() |>
  arrange(cluster, p_val_adj, desc(avg_log2FC))
write_csv(markers, file.path(tab_dir, pfx("markers_all.csv")))
top <- markers |>
  filter(p_val_adj < 0.05) |>
  group_by(cluster) |>
  slice_max(avg_log2FC, n = 10, with_ties = FALSE)
write_csv(top, file.path(tab_dir, pfx("markers_top10.csv")))

top5 <- top |>
  slice_max(avg_log2FC, n = 5, with_ties = FALSE) |>
  pull(gene) |>
  unique()
if (length(top5)) {
  save_plot(
    DotPlot(obj, features = top5, group.by = cluster_col) +
      RotatedAxis() +
      labs(title = "Top 5 markers per cluster"),
    fig_dir,
    pfx("markers_top5_dotplot.png"),
    w = max(12, length(top5) * 0.28),
    h = 8
  )
}

# Canonical PBMC markers, to make the first round of annotation easy.
canonical <- list(
  T = c("CD3E", "CD4", "CD8A", "IL7R", "CCR7", "FOXP3"),
  NK = c("NKG7", "GNLY", "KLRD1", "NCAM1"),
  B = c("MS4A1", "CD79A", "CD19"),
  Plasma = c("MZB1", "JCHAIN"),
  Mono = c("CD14", "LYZ", "FCGR3A", "S100A8"),
  DC = c("FCER1A", "CLEC10A", "LILRA4"),
  Other = c("PPBP", "HBB", "MKI67")
)
canonical <- map(canonical, ~ intersect(.x, rownames(obj)))
canonical <- canonical[lengths(canonical) > 0]
save_plot(
  DotPlot(obj, features = canonical, group.by = cluster_col) +
    RotatedAxis() +
    labs(title = "Canonical PBMC markers"),
  fig_dir,
  pfx("canonical_markers_dotplot.png"),
  w = 15,
  h = 8
)

# -----------------------------------------------------------------------------
# 6. Save
# -----------------------------------------------------------------------------
obj@misc$clustering <- list(
  cluster_col = cluster_col,
  resolutions = resolutions,
  npcs = opts$npcs,
  batch_col = opts$batch_col,
  nfeatures = opts$nfeatures,
  regress_mt = opts$regress_mt,
  excluded_var_genes = dropped,
  date = as.character(Sys.Date())
)
obj_path <- file.path(obj_dir, pfx("clustered.rds"))
saveRDS(obj, obj_path)
log_msg(
  "Saved ",
  ncol(obj),
  " cells, ",
  n_distinct(Idents(obj)),
  " clusters (",
  cluster_col,
  ") to ",
  obj_path
)
writeLines(
  capture.output(sessionInfo()),
  file.path(tab_dir, pfx("sessionInfo.txt"))
)
