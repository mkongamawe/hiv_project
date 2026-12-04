#!/usr/bin/env Rscript
# =============================================================================
# de_genesets.r — gene annotation and gene-set enrichment (GSEA) for a DE run
#
# Input : <out_dir>/tables/de/<run>/all_celltypes.csv   (from de_pseudobulk.r)
# Output: <out_dir>/tables/de/<run>/genesets/
#             de_annotated.csv        every tested gene x cell type with its
#                                     full name, type, location and function
#             de_significant_annotated.csv   genes significant in either method
#             gsea_results.csv        pathway x cell type: NES, p, padj,
#                                     leading-edge genes
#         <out_dir>/figures/de/<run>/genesets/
#             gsea_hallmark.png       Hallmark NES across cell types
#             gsea_top_<collection>.png
#         <out_dir>/objects/gene_annotation_human.csv   (cache, reused)
#         <out_dir>/objects/msigdb_human.rds             (cache, reused)
#
# Two different questions:
#   1. Gene annotation: "what is this gene?" One row per gene, from
#      org.Hs.eg.db (Bioconductor's offline copy of NCBI Gene: name, type,
#      cytoband, Entrez/Ensembl IDs) plus MyGene.info (NCBI/RefSeq function
#      summary and genomic position). MyGene needs internet once; the result
#      is cached. Without internet the offline columns are still filled.
#   2. Gene-set enrichment: "what do the changes mean together?" fgsea
#      (Korotkevich et al. 2021, bioRxiv 060012) on all tested genes ranked by
#      the DESeq2 Wald statistic (log2FC / SE), so no significance cut-off is
#      needed. With few samples per group this is more powerful than
#      counting single significant genes. Gene sets: MSigDB (msigdbr) Hallmark,
#      Reactome and GO Biological Process by default.
#
# Example:
#   uvr run src/masters_project/r/de_genesets.r -- \
#     --out_dir $RES --run ucsd_cohort_celltype_l2_high_vs_low
# =============================================================================

suppressPackageStartupMessages(library(optparse))

script_dir <- local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f))) else getwd()
})
source(file.path(script_dir, "qc_utils.r")) # log_msg(), save_plot(), packages
# Called by namespace: AnnotationDbi attaches S4Vectors, which masks dplyr.
for (pkg in c("fgsea", "msigdbr", "AnnotationDbi", "org.Hs.eg.db", "httr2")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Package '", pkg, "' is not installed (run uvr sync)")
}

opts <- parse_args(OptionParser(
  option_list = list(
    make_option("--out_dir", default = "results/seurat", help = "Same --out_dir as de_pseudobulk.r [%default]"),
    make_option("--run", help = "DE run folder name under tables/de/, e.g. ucsd_cohort_celltype_l2_high_vs_low [required]"),
    make_option("--collections", default = "H,C2:CP:REACTOME,C5:GO:BP",
                help = "MSigDB collections, 'collection' or 'collection:subcollection' [%default]"),
    make_option("--min_size", type = "integer", default = 15, help = "Smallest gene set tested [%default]"),
    make_option("--max_size", type = "integer", default = 500, help = "Largest gene set tested [%default]"),
    make_option("--fdr", type = "double", default = 0.05, help = "Adjusted p-value cut-off for plots/counts [%default]"),
    make_option("--n_top", type = "integer", default = 25, help = "Pathways per collection in the top-pathways plot [%default]"),
    make_option("--min_genes", type = "integer", default = 1000,
                help = "Skip GSEA for cell types with fewer ranked genes (unstable enrichment) [%default]"),
    make_option("--keep_ribo", action = "store_true", default = FALSE,
                help = "Keep ribosomal (RPS/RPL) and mitochondrial (MT-) genes in the GSEA ranking"),
    make_option("--no_mygene", action = "store_true", default = FALSE,
                help = "Do not contact MyGene.info (offline annotation only)"),
    make_option("--seed", type = "integer", default = 42)
  )
))
if (is.null(opts$run)) stop("--run is required (folder name under tables/de/)")
set.seed(opts$seed)

run_tab <- file.path(opts$out_dir, "tables", "de", opts$run)
de_file <- file.path(run_tab, "all_celltypes.csv")
if (!file.exists(de_file)) stop("Not found: ", de_file, " (run de_pseudobulk.r first)")
tab_dir <- file.path(run_tab, "genesets")
fig_dir <- file.path(opts$out_dir, "figures", "de", opts$run, "genesets")
obj_dir <- file.path(opts$out_dir, "objects")
walk(c(tab_dir, fig_dir, obj_dir), dir.create, recursive = TRUE, showWarnings = FALSE)

de <- read_csv(de_file, show_col_types = FALSE)
log_msg("Read ", nrow(de), " gene x cell type rows for ", n_distinct(de$celltype), " cell types")
# Seurat makes duplicated symbols unique with ".1"; strip for look-ups.
de <- de |> mutate(gene_key = sub("\\.[0-9]+$", "", gene))

# -----------------------------------------------------------------------------
# 1. Gene annotation (cached across runs)
# -----------------------------------------------------------------------------
ann_cache <- file.path(obj_dir, "gene_annotation_human.csv")
ann <- if (file.exists(ann_cache)) read_csv(ann_cache, show_col_types = FALSE, col_types = cols(.default = "c")) else NULL
todo <- setdiff(unique(de$gene_key), ann$gene)

offline_annotation <- function(genes) {
  db <- org.Hs.eg.db::org.Hs.eg.db
  is_ens <- grepl("^ENSG[0-9]+$", genes)
  ids <- tibble(gene = genes, entrez_id = NA_character_)
  look <- function(keys, keytype) {
    if (!length(keys)) return(setNames(character(), character()))
    r <- suppressMessages(AnnotationDbi::mapIds(db, keys = keys, keytype = keytype,
                                                column = "ENTREZID", multiVals = "first"))
    r[!is.na(r)]
  }
  sym <- look(genes[!is_ens], "SYMBOL")
  ali <- look(setdiff(genes[!is_ens], names(sym)), "ALIAS") # older / alternative symbols
  ens <- look(genes[is_ens], "ENSEMBL")
  hit <- c(sym, ali, ens)
  ids$entrez_id <- unname(hit[ids$gene])
  ok <- unique(na.omit(ids$entrez_id))
  info <- if (length(ok)) {
    suppressMessages(AnnotationDbi::select(db, keys = ok, keytype = "ENTREZID",
                                           columns = c("SYMBOL", "GENENAME", "GENETYPE", "MAP", "ENSEMBL"))) |>
      as_tibble() |>
      group_by(ENTREZID) |>
      summarise(official_symbol = first(SYMBOL), full_name = first(GENENAME),
                gene_type = first(GENETYPE), cytoband = first(MAP),
                ensembl_id = paste(unique(na.omit(ENSEMBL)), collapse = ";"), .groups = "drop")
  } else tibble(ENTREZID = character())
  ids |>
    left_join(info, by = c("entrez_id" = "ENTREZID")) |>
    mutate(chromosome = str_extract(cytoband, "^[0-9XYM]+"))
}

mygene_annotation <- function(genes) {
  # Batch POST to MyGene.info; only gene symbols / Ensembl IDs are sent.
  out <- list()
  for (chunk in split(genes, ceiling(seq_along(genes) / 1000))) {
    resp <- tryCatch(
      httr2::request("https://mygene.info/v3/query") |>
        httr2::req_user_agent("scRNAseq-pipeline (R httr2)") |>
        httr2::req_body_form(
          q = paste(chunk, collapse = ","),
          scopes = "symbol,alias,ensembl.gene",
          fields = "symbol,summary,genomic_pos.chr,genomic_pos.start,genomic_pos.end,genomic_pos.strand",
          species = "human", dotfield = "true"
        ) |>
        httr2::req_timeout(60) |>
        httr2::req_retry(max_tries = 2) |>
        httr2::req_perform() |>
        httr2::resp_body_json(),
      error = function(e) {
        log_msg("MyGene.info not reachable (", conditionMessage(e), "); summaries left empty")
        NULL
      }
    )
    if (is.null(resp)) return(NULL)
    first_val <- function(x) if (is.null(x)) NA_character_ else as.character(unlist(x)[1])
    out[[length(out) + 1]] <- map_dfr(resp, function(h) {
      if (isTRUE(h$notfound)) return(tibble(gene = h$query))
      tibble(gene = h$query, summary = first_val(h$summary),
             mg_chr = first_val(h[["genomic_pos.chr"]]), start = first_val(h[["genomic_pos.start"]]),
             end = first_val(h[["genomic_pos.end"]]), strand = first_val(h[["genomic_pos.strand"]]))
    }) |> distinct(gene, .keep_all = TRUE) # first hit per query
    log_msg("  MyGene.info: ", min(length(out) * 1000, length(genes)), " / ", length(genes), " queried")
  }
  bind_rows(out)
}

if (length(todo)) {
  log_msg("Annotating ", length(todo), " new genes (org.Hs.eg.db", if (!opts$no_mygene) " + MyGene.info", ")")
  new_ann <- offline_annotation(todo)
  mg <- if (!opts$no_mygene) mygene_annotation(todo) else NULL
  if (!is.null(mg) && nrow(mg)) {
    new_ann <- new_ann |>
      left_join(select(mg, any_of(c("gene", "summary", "mg_chr", "start", "end", "strand"))), by = "gene") |>
      mutate(chromosome = coalesce(chromosome, mg_chr), strand = recode(strand, `1` = "+", `-1` = "-")) |>
      select(-mg_chr)
  }
  new_ann <- new_ann |> mutate(across(everything(), as.character), annotated_on = as.character(Sys.Date()))
  # Genes whose MyGene look-up failed this time are not cached, so a later run
  # with internet fills them in.
  keep_cols <- c("gene", "official_symbol", "full_name", "gene_type", "chromosome", "cytoband",
                 "start", "end", "strand", "entrez_id", "ensembl_id", "summary", "annotated_on")
  ann <- bind_rows(ann, new_ann) |>
    select(any_of(keep_cols)) |>
    distinct(gene, .keep_all = TRUE)
  cache_rows <- if (is.null(mg)) ann |> filter(!gene %in% todo) else ann
  write_csv(cache_rows, ann_cache)
}
ann_cols <- setdiff(colnames(ann), c("gene", "annotated_on"))
log_msg("Annotation: ", sum(!is.na(ann$full_name[ann$gene %in% de$gene_key])), " of ",
        n_distinct(de$gene_key), " genes named; ",
        sum(!is.na(ann$summary[ann$gene %in% de$gene_key]) & "summary" %in% colnames(ann)), " with a function summary")

de_ann <- de |>
  left_join(ann |> select(gene, all_of(ann_cols)), by = c("gene_key" = "gene")) |>
  select(-gene_key)
write_csv(de_ann, file.path(tab_dir, "de_annotated.csv"))
sig_cols <- intersect(c("deseq2_sig", "edger_sig"), colnames(de_ann))
de_sig <- de_ann |>
  filter(if_any(all_of(sig_cols), ~ .x %in% TRUE)) |>
  arrange(celltype, desc(sig_both %in% TRUE), across(any_of("deseq2_padj")))
write_csv(de_sig, file.path(tab_dir, "de_significant_annotated.csv"))
log_msg(nrow(de_sig), " significant gene x cell type rows written with annotation")

# -----------------------------------------------------------------------------
# 2. Gene sets (cached)
# -----------------------------------------------------------------------------
gs_cache <- file.path(obj_dir, "msigdb_human.rds")
collections <- trimws(strsplit(opts$collections, ",")[[1]])
gs_all <- if (file.exists(gs_cache)) readRDS(gs_cache) else list()
for (cl in setdiff(collections, names(gs_all))) {
  parts <- strsplit(cl, ":")[[1]]
  sub_cl <- if (length(parts) > 1) paste(parts[-1], collapse = ":") else NULL
  log_msg("Fetching MSigDB ", cl, " via msigdbr (needs internet once)")
  m <- if (is.null(sub_cl)) {
    msigdbr::msigdbr(species = "Homo sapiens", collection = parts[1])
  } else {
    msigdbr::msigdbr(species = "Homo sapiens", collection = parts[1], subcollection = sub_cl)
  }
  gs_all[[cl]] <- split(m$gene_symbol, m$gs_name) |> map(unique)
  saveRDS(gs_all, gs_cache)
}
gs_version <- tryCatch(as.character(packageVersion("msigdbr")), error = function(e) NA)

# -----------------------------------------------------------------------------
# 3. GSEA per cell type x collection
# -----------------------------------------------------------------------------
rank_stat <- function(d) {
  if (all(c("deseq2_log2FC", "deseq2_lfcSE") %in% colnames(d)) && any(!is.na(d$deseq2_lfcSE))) {
    s <- d$deseq2_log2FC / d$deseq2_lfcSE # DESeq2 Wald statistic
  } else {
    s <- sign(d$edger_log2FC) * -log10(d$edger_pvalue)
  }
  names(s) <- sub("\\.[0-9]+$", "", d$gene)
  # Ribosomal-protein genes (~80) move together, so a small per-sample shift
  # in ribosomal content (usually cell size/quality, not biology) makes dozens
  # of translation gene sets "significant". In a null test (no true DE) they
  # were the only false positives, so they are left out by default.
  if (!opts$keep_ribo) s <- s[!grepl("^(RP[SL][0-9]|MT-|MRP[SL])", names(s))]
  s <- s[is.finite(s)]
  s <- s[!duplicated(names(s))]
  sort(s, decreasing = TRUE)
}

gsea <- list()
for (ct in sort(unique(de$celltype))) {
  stats <- rank_stat(filter(de, celltype == ct))
  if (length(stats) < opts$min_genes) {
    log_msg("  ", ct, ": skipped, only ", length(stats), " ranked genes (< --min_genes ", opts$min_genes, ")")
    next
  }
  for (cl in collections) {
    pw <- map(gs_all[[cl]], ~ intersect(.x, names(stats)))
    pw <- pw[lengths(pw) >= opts$min_size & lengths(pw) <= opts$max_size]
    if (!length(pw)) next
    r <- suppressWarnings(fgsea::fgsea(pathways = pw, stats = stats, eps = 0,
                                       minSize = opts$min_size, maxSize = opts$max_size))
    if (!nrow(r)) next
    gsea[[paste(ct, cl)]] <- as_tibble(r) |>
      transmute(celltype = ct, collection = cl, pathway, NES, pval, padj, size,
                leading_edge = map_chr(leadingEdge, ~ paste(head(.x, 30), collapse = ";")))
  }
  n_sig <- sum(map_int(gsea[startsWith(names(gsea), paste0(ct, " "))], ~ sum(.x$padj < opts$fdr, na.rm = TRUE)))
  log_msg("  ", ct, ": ", length(stats), " ranked genes, ", n_sig, " gene sets at FDR < ", opts$fdr)
}
gsea <- bind_rows(gsea) |> arrange(collection, celltype, pval)
write_csv(gsea, file.path(tab_dir, "gsea_results.csv"))

gsea |>
  group_by(collection, celltype) |>
  summarise(sets_tested = n(), up = sum(padj < opts$fdr & NES > 0, na.rm = TRUE),
            down = sum(padj < opts$fdr & NES < 0, na.rm = TRUE), .groups = "drop") |>
  write_csv(file.path(tab_dir, "gsea_summary.csv"))

# -----------------------------------------------------------------------------
# 4. Plots
# -----------------------------------------------------------------------------
nice <- function(x) {
  x |>
    str_remove("^(HALLMARK|REACTOME|GOBP)_") |>
    str_replace_all("_", " ") |>
    str_to_sentence() |>
    str_trunc(60)
}
dot <- function(d, title, subtitle) {
  ggplot(d, aes(celltype, fct_reorder(nice(pathway), NES, .fun = mean), colour = NES,
                size = -log10(pmax(padj, 1e-10)))) +
    geom_point() +
    geom_point(data = filter(d, padj < opts$fdr), shape = 21, colour = "black", stroke = 0.6) +
    scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B") +
    scale_size_area(max_size = 6, name = "-log10 padj") +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}
contrast_txt <- str_extract(opts$run, "[^_]+_vs_[^_]+$") |> str_replace("_vs_", " vs ")
sub_txt <- paste0("NES > 0: higher in ", str_extract(contrast_txt, "^\\S+"),
                  ".\nOutlined: FDR < ", opts$fdr, ". Ranked by DESeq2 Wald statistic")

if ("H" %in% collections && any(gsea$collection == "H")) {
  hd <- filter(gsea, collection == "H")
  keep_pw <- hd |> group_by(pathway) |> filter(any(padj < 0.25, na.rm = TRUE)) |> pull(pathway) |> unique()
  if (length(keep_pw)) {
    p <- dot(filter(hd, pathway %in% keep_pw), paste0("Hallmark gene sets: ", contrast_txt), sub_txt)
    save_plot(p, fig_dir, "gsea_hallmark.png", w = 3 + 0.5 * n_distinct(hd$celltype),
              h = 2 + 0.22 * length(keep_pw))
  }
}
for (cl in setdiff(collections, "H")) {
  cd <- filter(gsea, collection == cl)
  if (!nrow(cd)) next
  top_pw <- cd |>
    filter(padj < opts$fdr) |>
    group_by(pathway) |>
    summarise(best = min(padj), .groups = "drop") |>
    slice_min(best, n = opts$n_top, with_ties = FALSE) |>
    pull(pathway)
  if (!length(top_pw)) next
  p <- dot(filter(cd, pathway %in% top_pw), paste0(cl, ": top gene sets, ", contrast_txt), sub_txt)
  save_plot(p, fig_dir, paste0("gsea_top_", gsub("[^A-Za-z0-9]+", "_", cl), ".png"),
            w = 4 + 0.5 * n_distinct(cd$celltype), h = 2 + 0.22 * length(top_pw))
}

writeLines(c(capture.output(sessionInfo()), paste("msigdbr", gs_version)),
           file.path(tab_dir, "sessionInfo.txt"))
log_msg("Done. Tables: ", tab_dir, "  Figures: ", fig_dir)
