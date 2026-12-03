#!/usr/bin/env Rscript
# =============================================================================
# de_pseudobulk.r — pseudobulk differential expression per cell type
#
# Input : <out_dir>/objects/<cohort>_annotated.rds   (from hierarchical_annotation.r)
# Output: <out_dir>/tables/de/<cohort>_<level>_<test>_vs_<ref>/
#             summary.csv                 one row per cell type: samples, cells,
#                                         genes tested, DE counts, or why skipped
#             all_celltypes.csv           every gene x cell type, both methods
#             <celltype>.csv              per cell type, sorted by DESeq2 padj
#             cells_per_sample.csv        cells behind each pseudobulk sample
#         <out_dir>/figures/de/<same folder name>/
#             de_counts.png, sample_pca.png, volcano_<celltype>.png
#         <out_dir>/objects/<cohort>_pseudobulk_<level>.rds
#             summed counts for every sample x cell type (all conditions),
#             for later use (GSEA, plots, other contrasts)
#
# Why pseudobulk: cells from the same person are not independent replicates.
# Testing single cells treats thousands of cells as replicates and gives
# false positives (Squair et al. 2021 Nat Commun 12:5692). Summing counts per
# sample and cell type, then testing samples, keeps the person as the unit
# of replication (Crowell et al. 2020 Nat Commun 11:6077).
#
# Methods (--method):
#   deseq2  DESeq2 Wald test; log2 fold changes also shrunk with apeglm
#           (log2FC_shrunk), which is better for ranking and plotting.
#   edger   edgeR quasi-likelihood F-test (glmQLFit / glmQLFTest).
#   both    (default) runs both and flags genes significant in both. With
#           few samples per group, agreement is a useful robustness check.
#
# Counts: the RNA assay holds the ambient-corrected counts (SoupX / decontX).
# Use those: ambient contamination can differ by condition (UCSD: higher in
# high viral load), and uncorrected ambient RNA then looks like DE in every
# cell type. --assay RNA_uncorrected is available as a sensitivity check.
#
# Example (UCSD: high vs low viral load; the single control is left out):
#   uvr run src/masters_project/r/de_pseudobulk.r -- \
#     --input $RES/objects/ucsd_cohort_annotated.rds \
#     --cohort ucsd_cohort --out_dir $RES --contrast high,low
# =============================================================================

suppressPackageStartupMessages(library(optparse))

script_dir <- local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f))) else getwd()
})
source(file.path(script_dir, "qc_utils.r")) # log_msg(), save_plot(), packages
# DESeq2 and edgeR are called by namespace (DESeq2::, edgeR::): attaching them
# pulls in S4Vectors, which masks dplyr verbs.
for (pkg in c("DESeq2", "edgeR", "limma", "ggrepel")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is not installed (run uvr sync)")
  }
}

opts <- parse_args(OptionParser(
  option_list = list(
    make_option(
      "--input",
      help = "Annotated Seurat object (<cohort>_annotated.rds) [required]"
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
      "--contrast",
      help = "Test and reference level of --condition_col,
      e.g. 'high,low' [required]"
    ),
    make_option(
      "--condition_col",
      default = "condition",
      help = "Metadata column with the groups [%default]"
    ),
    make_option(
      "--sample_col",
      default = "sample_id",
      help = "Column identifying the biological replicate
      (one pseudobulk per value) [%default]"
    ),
    make_option(
      "--level",
      default = "celltype_l2",
      help = "Cell type column to test within:
      celltype_l1 or celltype_l2 [%default]"
    ),
    make_option(
      "--keep_states",
      action = "store_true",
      default = FALSE,
      help = "Keep '(proliferating)' sub-labels separate
      (default: merge them into the base type)"
    ),
    make_option(
      "--covariates",
      default = "",
      help = "Comma-separated sample-level columns added to the design,
      e.g. 'donor_id' for paired samples or 'sex' ['']"
    ),
    make_option(
      "--assay",
      default = "RNA",
      help = "Assay with raw (integer) counts [%default]"
    ),
    make_option(
      "--method",
      default = "both",
      help = "deseq2, edger or both [%default]"
    ),
    make_option(
      "--min_cells",
      type = "integer",
      default = 10,
      help = "Minimum cells for a sample to contribute to a cell type 
      [%default]"
    ),
    make_option(
      "--min_samples",
      type = "integer",
      default = 2,
      help = "Minimum samples per group to test a cell type [%default]"
    ),
    make_option(
      "--fdr",
      type = "double",
      default = 0.05,
      help = "Adjusted p-value cut-off [%default]"
    ),
    make_option(
      "--exclude_genes",
      default = "",
      help = "Regex of genes to leave out, e.g. '^MT-|^RP[SL]' (default: none)"
    ),
    make_option(
      "--n_labels",
      type = "integer",
      default = 12,
      help = "Genes labelled per volcano plot [%default]"
    ),
    make_option("--seed", type = "integer", default = 42)
  )
))
if (is.null(opts$input)) {
  stop("--input is required")
}
if (is.null(opts$contrast)) {
  stop("--contrast is required, e.g. --contrast high,low")
}
contrast <- trimws(strsplit(opts$contrast, ",")[[1]])
if (length(contrast) != 2) {
  stop("--contrast needs exactly two levels: test,reference")
}
test_lvl <- contrast[1]
ref_lvl <- contrast[2]
methods <- switch(
  opts$method,
  both = c("deseq2", "edger"),
  deseq2 = "deseq2",
  edger = "edger",
  stop("--method must be deseq2, edger or both")
)
covariates <- trimws(strsplit(opts$covariates, ",")[[1]])
covariates <- covariates[nzchar(covariates)]
set.seed(opts$seed)

safe <- function(x) {
  gsub("[^A-Za-z0-9]+", "_", x) |> gsub(pattern = "^_|_$", replacement = "")
}
run_tag <- paste(
  opts$cohort,
  opts$level,
  safe(test_lvl),
  "vs",
  safe(ref_lvl),
  sep = "_"
)
fig_dir <- file.path(opts$out_dir, "figures", "de", run_tag)
tab_dir <- file.path(opts$out_dir, "tables", "de", run_tag)
obj_dir <- file.path(opts$out_dir, "objects")
walk(
  c(fig_dir, tab_dir, obj_dir),
  dir.create,
  recursive = TRUE,
  showWarnings = FALSE
)

# -----------------------------------------------------------------------------
# 1. Load and check metadata
# -----------------------------------------------------------------------------
log_msg("Reading ", opts$input)
obj <- readRDS(opts$input)
md <- obj@meta.data
need <- c(opts$sample_col, opts$condition_col, opts$level, covariates)
miss <- setdiff(need, colnames(md))
if (length(miss)) {
  stop("Columns not in the object: ", toString(miss))
}
for (lvl in contrast) {
  if (!lvl %in% md[[opts$condition_col]]) {
    stop(
      "'",
      lvl,
      "' is not a value of ",
      opts$condition_col,
      ". Values: ",
      toString(sort(unique(md[[opts$condition_col]])))
    )
  }
}

celltype <- as.character(md[[opts$level]])
if (!opts$keep_states) {
  celltype <- sub(" \\(proliferating\\)$", "", celltype)
}
sample <- as.character(md[[opts$sample_col]])

# Sample-level table: one row per sample. Condition and covariates must be
# constant within a sample, otherwise --sample_col is not the replicate unit.
sample_info <- md |>
  mutate(.sample = sample) |>
  group_by(.sample) |>
  summarise(
    across(all_of(unique(c(opts$condition_col, covariates))), ~ n_distinct(.x)),
    .groups = "drop"
  )
not_const <- names(which(sapply(select(sample_info, -.sample), max) > 1))
if (length(not_const)) {
  stop(
    "Not constant within ",
    opts$sample_col,
    ": ",
    toString(not_const),
    ". Use a --sample_col that identifies the biological replicate."
  )
}
sample_info <- md |>
  mutate(.sample = sample) |>
  distinct(
    .sample,
    across(all_of(unique(c(opts$condition_col, covariates))))
  ) |>
  rename(sample = .sample, condition = all_of(opts$condition_col))
log_msg(
  "Samples per condition: ",
  paste(
    names(table(sample_info$condition)),
    table(sample_info$condition),
    sep = "=",
    collapse = ", "
  )
)

# -----------------------------------------------------------------------------
# 2. Pseudobulk: sum raw counts per sample x cell type (all samples kept)
# -----------------------------------------------------------------------------
log_msg("Summing ", opts$assay, " counts per sample x ", opts$level)
assay_obj <- obj[[opts$assay]]
if (
  inherits(assay_obj, "Assay5") &&
    length(Layers(assay_obj, search = "counts")) > 1
) {
  assay_obj <- JoinLayers(assay_obj) # clustering.r split RNA by batch
}
counts <- LayerData(assay_obj, layer = "counts")
counts <- counts[, rownames(md)]
rm(obj, assay_obj)
invisible(gc(verbose = FALSE))
if (any(counts@x != round(counts@x))) {
  stop("Assay ", opts$assay, " does not hold integer counts")
}
if (nzchar(opts$exclude_genes)) {
  drop_g <- grepl(opts$exclude_genes, rownames(counts))
  log_msg("Excluding ", sum(drop_g), " genes matching ", opts$exclude_genes)
  counts <- counts[!drop_g, ]
}

keep_cells <- !is.na(celltype)
key <- factor(paste(celltype, sample, sep = "|||")[keep_cells])
indicator <- Matrix::sparseMatrix(
  i = seq_along(key),
  j = as.integer(key),
  x = 1,
  dims = c(length(key), nlevels(key)),
  dimnames = list(NULL, levels(key))
)
pb_counts <- counts[, keep_cells] %*% indicator
pb_info <- tibble(
  pb_id = levels(key),
  celltype = sub("\\|\\|\\|.*$", "", levels(key)),
  sample = sub("^.*\\|\\|\\|", "", levels(key)),
  n_cells = as.integer(table(key)[levels(key)])
) |>
  left_join(sample_info, by = "sample")
rm(counts, indicator)
invisible(gc(verbose = FALSE))

saveRDS(
  list(
    counts = pb_counts,
    info = pb_info,
    level = opts$level,
    assay = opts$assay,
    keep_states = opts$keep_states,
    date = Sys.time()
  ),
  file.path(obj_dir, paste0(opts$cohort, "_pseudobulk_", opts$level, ".rds"))
)
pb_info |>
  select(celltype, sample, condition, n_cells) |>
  pivot_wider(names_from = sample, values_from = n_cells, values_fill = 0) |>
  arrange(celltype) |>
  write_csv(file.path(tab_dir, "cells_per_sample.csv"))
log_msg(
  nrow(pb_info),
  " pseudobulk samples across ",
  n_distinct(pb_info$celltype),
  " cell types"
)

# -----------------------------------------------------------------------------
# 3. Test each cell type
# -----------------------------------------------------------------------------
design_formula <- as.formula(paste(
  "~",
  paste(c(covariates, "group"), collapse = " + ")
))
log_msg(
  "Design: ",
  deparse(design_formula),
  "  (group: ",
  test_lvl,
  " vs ",
  ref_lvl,
  ")"
)

run_deseq2 <- function(cnt, cd) {
  dds <- DESeq2::DESeqDataSetFromMatrix(
    round(as.matrix(cnt)),
    colData = cd,
    design = design_formula
  )
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  coef <- "group_test_vs_ref"
  res <- DESeq2::results(dds, name = coef, alpha = opts$fdr)
  # apeglm's optimiser warns ("line search routine failed") on genes with
  # very few counts; the estimates are still returned, so the warning is muted.
  shrunk <- tryCatch(
    suppressWarnings(DESeq2::lfcShrink(
      dds,
      coef = coef,
      type = "apeglm",
      quiet = TRUE
    ))$log2FoldChange,
    error = function(e) {
      log_msg(
        "  apeglm shrinkage failed (",
        conditionMessage(e),
        "); using normal"
      )
      DESeq2::lfcShrink(
        dds,
        coef = coef,
        type = "normal",
        quiet = TRUE
      )$log2FoldChange
    }
  )
  tibble(
    gene = rownames(res),
    baseMean = res$baseMean,
    deseq2_log2FC = res$log2FoldChange,
    deseq2_log2FC_shrunk = shrunk,
    deseq2_lfcSE = res$lfcSE,
    deseq2_pvalue = res$pvalue,
    deseq2_padj = res$padj
  )
}

run_edger <- function(cnt, cd) {
  y <- edgeR::DGEList(as.matrix(cnt))
  y <- edgeR::calcNormFactors(y)
  dm <- model.matrix(design_formula, data = cd)
  y <- edgeR::estimateDisp(y, dm)
  fit <- edgeR::glmQLFit(y, dm, robust = TRUE)
  qlf <- edgeR::glmQLFTest(fit, coef = "grouptest")
  tt <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
  tibble(
    gene = rownames(tt),
    edger_log2FC = tt$logFC,
    edger_logCPM = tt$logCPM,
    edger_pvalue = tt$PValue,
    edger_padj = tt$FDR
  )
}

results <- list()
summary_rows <- list()
pca_rows <- list()
skip <- function(ct, n_t, n_r, cells, reason) {
  log_msg("  ", ct, ": skipped (", reason, ")")
  tibble(
    celltype = ct,
    n_samples_test = n_t,
    n_samples_ref = n_r,
    n_cells = cells,
    status = reason
  )
}

for (ct in sort(unique(pb_info$celltype))) {
  info <- pb_info |>
    filter(celltype == ct, condition %in% contrast)
  used <- filter(info, n_cells >= opts$min_cells)
  n_t <- sum(used$condition == test_lvl)
  n_r <- sum(used$condition == ref_lvl)
  if (n_t < opts$min_samples || n_r < opts$min_samples) {
    summary_rows[[ct]] <- skip(
      ct,
      n_t,
      n_r,
      sum(used$n_cells),
      paste0(
        "fewer than ",
        opts$min_samples,
        " samples per group with >= ",
        opts$min_cells,
        " cells"
      )
    )
    next
  }
  cd <- used |>
    mutate(
      group = factor(
        if_else(condition == test_lvl, "test", "ref"),
        levels = c("ref", "test")
      )
    ) |>
    as.data.frame()
  rownames(cd) <- cd$pb_id
  for (cv in covariates) {
    if (is.character(cd[[cv]])) cd[[cv]] <- factor(cd[[cv]])
  }
  dm <- model.matrix(design_formula, data = cd)
  if (qr(dm)$rank < ncol(dm) || nrow(dm) <= ncol(dm)) {
    summary_rows[[ct]] <- skip(
      ct,
      n_t,
      n_r,
      sum(used$n_cells),
      "design not estimable (covariate confounded with group or too few samples)"
    )
    next
  }
  cnt <- pb_counts[, cd$pb_id, drop = FALSE]
  keep <- edgeR::filterByExpr(as.matrix(cnt), group = cd$group)
  cnt <- cnt[keep, , drop = FALSE]
  if (nrow(cnt) < 50) {
    summary_rows[[ct]] <- skip(
      ct,
      n_t,
      n_r,
      sum(used$n_cells),
      "fewer than 50 genes pass filterByExpr"
    )
    next
  }
  log_msg(
    "  ",
    ct,
    ": ",
    n_t,
    " vs ",
    n_r,
    " samples, ",
    sum(used$n_cells),
    " cells, ",
    nrow(cnt),
    " genes"
  )

  # Sample-level PCA on log-CPM of the most variable genes: with few samples,
  # one odd sample can drive the whole result, so look at this first.
  lcpm <- edgeR::cpm(
    edgeR::calcNormFactors(edgeR::DGEList(as.matrix(cnt))),
    log = TRUE,
    prior.count = 2
  )
  top <- head(order(apply(lcpm, 1, var), decreasing = TRUE), 500)
  pc <- prcomp(t(lcpm[top, , drop = FALSE]))
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2))
  pca_rows[[ct]] <- tibble(
    celltype = sprintf("%s\n(PC1 %d%%, PC2 %d%%)", ct, ve[1], ve[2]),
    sample = cd$sample,
    condition = cd$condition,
    n_cells = cd$n_cells,
    PC1 = pc$x[, 1],
    PC2 = pc$x[, 2]
  )

  res <- tibble(gene = rownames(cnt))
  status <- "tested"
  for (m in methods) {
    r <- tryCatch(
      if (m == "deseq2") run_deseq2(cnt, cd) else run_edger(cnt, cd),
      error = function(e) {
        log_msg("  ", ct, ": ", m, " failed: ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(r)) {
      status <- paste(status, "-", m, "failed")
    } else {
      res <- left_join(res, r, by = "gene")
    }
  }
  sig_cols <- intersect(c("deseq2_padj", "edger_padj"), colnames(res))
  if (!length(sig_cols)) {
    summary_rows[[ct]] <- skip(
      ct,
      n_t,
      n_r,
      sum(used$n_cells),
      "all methods failed"
    )
    next
  }
  for (sc in sig_cols) {
    m <- sub("_padj$", "", sc)
    res[[paste0(m, "_sig")]] <- !is.na(res[[sc]]) & res[[sc]] < opts$fdr
  }
  res$sig_both <- if (length(sig_cols) == 2) {
    res$deseq2_sig & res$edger_sig
  } else {
    NA
  }
  rank_col <- sig_cols[1]
  res <- res |>
    mutate(celltype = ct, .before = 1) |>
    arrange(.data[[rank_col]])
  write_csv(res, file.path(tab_dir, paste0(safe(ct), ".csv")))
  results[[ct]] <- res

  lfc_col <- if ("deseq2_log2FC" %in% colnames(res)) {
    "deseq2_log2FC"
  } else {
    "edger_log2FC"
  }
  count_dir <- function(m, dir) {
    s <- res[[paste0(m, "_sig")]]
    if (is.null(s)) {
      return(NA_integer_)
    }
    lfc <- res[[paste0(m, "_log2FC")]]
    sum(s & (if (dir == "up") lfc > 0 else lfc < 0), na.rm = TRUE)
  }
  summary_rows[[ct]] <- tibble(
    celltype = ct,
    n_samples_test = n_t,
    n_samples_ref = n_r,
    n_cells = sum(used$n_cells),
    status = status,
    genes_tested = nrow(res),
    deseq2_up = count_dir("deseq2", "up"),
    deseq2_down = count_dir("deseq2", "down"),
    edger_up = count_dir("edger", "up"),
    edger_down = count_dir("edger", "down"),
    both_sig = if (length(sig_cols) == 2) sum(res$sig_both) else NA_integer_
  )

  # Volcano (DESeq2 if run, else edgeR): x = shrunk log2FC where available.
  m <- sub("_padj$", "", rank_col)
  x_col <- if (m == "deseq2") "deseq2_log2FC_shrunk" else "edger_log2FC"
  vd <- res |>
    transmute(
      gene,
      lfc = .data[[x_col]],
      p = .data[[paste0(m, "_pvalue")]],
      padj = .data[[rank_col]],
      sig = .data[[paste0(m, "_sig")]],
      both = if (length(sig_cols) == 2) sig_both else sig
    ) |>
    filter(!is.na(p)) |>
    mutate(
      class = case_when(
        both ~ "significant (both methods)",
        sig ~ paste0("significant (", m, " only)"),
        TRUE ~ "not significant"
      )
    )
  lab <- vd |> filter(sig) |> arrange(padj) |> head(opts$n_labels)
  p_v <- ggplot(vd, aes(lfc, -log10(p), colour = class)) +
    geom_point(size = 0.8, alpha = 0.7) +
    ggrepel::geom_text_repel(
      data = lab,
      aes(label = gene),
      size = 3,
      colour = "black",
      max.overlaps = Inf,
      min.segment.length = 0
    ) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    scale_colour_manual(
      values = c(
        "not significant" = "grey75",
        "significant (both methods)" = "#B2182B",
        "significant (deseq2 only)" = "#F4A582",
        "significant (edger only)" = "#F4A582"
      )
    ) +
    labs(
      title = paste0(ct, ": ", test_lvl, " vs ", ref_lvl),
      subtitle = sprintf(
        "%d vs %d samples, %s cells, %d genes tested; FDR < %.2f",
        n_t,
        n_r,
        format(sum(used$n_cells), big.mark = ","),
        nrow(res),
        opts$fdr
      ),
      x = if (m == "deseq2") {
        "log2 fold change (apeglm-shrunk)"
      } else {
        "log2 fold change"
      },
      y = "-log10 p-value",
      colour = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
  save_plot(p_v, fig_dir, paste0("volcano_", safe(ct), ".png"), w = 8, h = 7)
}

# -----------------------------------------------------------------------------
# 4. Summaries and plots
# -----------------------------------------------------------------------------
summary_tab <- bind_rows(summary_rows) |> arrange(celltype)
write_csv(summary_tab, file.path(tab_dir, "summary.csv"))
print(summary_tab, n = Inf, width = Inf)

if (length(results)) {
  write_csv(bind_rows(results), file.path(tab_dir, "all_celltypes.csv"))

  count_long <- summary_tab |>
    filter(str_starts(status, "tested")) |>
    select(
      celltype,
      any_of(c("deseq2_up", "deseq2_down", "edger_up", "edger_down"))
    ) |>
    pivot_longer(
      -celltype,
      names_to = c("method", "direction"),
      names_sep = "_",
      values_to = "n"
    ) |>
    filter(!is.na(n)) |>
    mutate(n = if_else(direction == "down", -n, n))
  p_c <- ggplot(count_long, aes(n, fct_rev(celltype), fill = direction)) +
    geom_col() +
    geom_vline(xintercept = 0, colour = "grey40") +
    facet_wrap(~method) +
    scale_fill_manual(values = c(up = "#B2182B", down = "#2166AC")) +
    labs(
      title = paste0("DE genes per cell type: ", test_lvl, " vs ", ref_lvl),
      subtitle = paste0("FDR < ", opts$fdr, "; up = higher in ", test_lvl),
      x = "genes",
      y = NULL
    ) +
    theme_minimal(base_size = 11)
  save_plot(
    p_c,
    fig_dir,
    "de_counts.png",
    w = 10,
    h = max(4, 0.35 * nrow(summary_tab) + 2)
  )

  pca_df <- bind_rows(pca_rows)
  n_ct <- n_distinct(pca_df$celltype)
  p_p <- ggplot(pca_df, aes(PC1, PC2, colour = condition)) +
    geom_point(aes(size = n_cells)) +
    ggrepel::geom_text_repel(
      aes(label = sample),
      size = 2.5,
      show.legend = FALSE
    ) +
    facet_wrap(~celltype, scales = "free") +
    scale_size_area(max_size = 4) +
    labs(
      title = "Pseudobulk samples per cell type (log-CPM, top 500 variable genes)",
      subtitle = "Samples should group by condition; a sample far from all others drives results"
    ) +
    theme_bw(base_size = 9)
  save_plot(
    p_p,
    fig_dir,
    "sample_pca.png",
    w = 4 * min(n_ct, 4) + 2,
    h = 3.5 * ceiling(n_ct / 4) + 1.5
  )
}

writeLines(capture.output(sessionInfo()), file.path(tab_dir, "sessionInfo.txt"))
log_msg("Done. Tables: ", tab_dir, "  Figures: ", fig_dir)
