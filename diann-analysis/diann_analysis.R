# ==============================================================================
# diann_analysis.R
#
# Standard analysis of a DIA-NN 2.x report:
# -> protein roll-up (MaxLFQ) 
# -> filtering 
# -> normalisation 
# -> QC and outlier
# -> inspection 
# -> optional imputation 
# -> differential expression (limma)
#
# How to use: 
# copy this script into your project folder, edit the Settings
# section, then run it section by section in RStudio 
# ==============================================================================

# SETTINGS ---------------------------------------------------------------------

# Paths
report_file <- "/path/to/report.parquet" # DIA-NN parquet file
metadata_file <- "/path/to/metadata.csv"  # template written here if missing
output_dir <- file.path(dirname(report_file), "analysis_results")

# Run-name fields ("_" separated) used to pre-fill metadata template
# see README, "Naming runs" 
# Use character(0) to skip parsing
run_name_fields <- c("date", "instrument", "operator", "project",
                     "group", "replicate", "injection")

# Identification filters for DIA-NN
q_value <- 0.01
pg_q_value <- 0.01
global_pg_q_value <- 0.01
contaminant_protein_pattern <- "cRAP" # regex on Protein.Group
contaminant_gene_pattern <- "^KRT[0-9]" # regex on Genes (case-insensitive)
use_cached_proteins <- TRUE # FALSE: redo the roll-up (needed after changing filters)

# Presence filter
min_presence <- 0.33 # min. fraction needed per group for a protein to be kept

# Normalisation
# character(0) for none
normalisation <- c("vsn", "median")  # steps applied in order: "vsn", "median",
# both, or character(0) for none

# Imputation (applied after QC, before differential expression)
impute <- FALSE
impute_shift <- 1.8 # downshift from each sample's mean in SDs
impute_scale <- 0.3 # width of imputed distribution as a fraction of SD
impute_seed <- 42

# Design
covariates <- character(0)  # metadata columns added as fixed effects, e.g. "batch"
block <- NULL # metadata column with the biological unit, e.g. "replicate"
block_method <- "random" # "random" (duplicateCorrelation) or "fixed" (in the design)

# Contrasts: c(first, second)
# Positive log2FC = higher in first
contrasts <- list(
  c("CA1", "CA3"),
  c("CA1",  "DG")
)

# Differential expression
fdr <- 0.05 # adjusted p cutoff
fc_threshold <- 1.1 # linear fold change threshold
min_values_per_group <- 2 # observed (non-imputed) values required per group

# Plots
generate_pdf <- FALSE # TRUE: all plots to analysis_plots.pdf; FALSE: show in RStudio
group_order <- NULL # e.g. c("CA1", "CA3", "DG"); NULL = order of first appearance
group_colors <- NULL # NULL = ggsci npg palette, or c(CA1 = "#00798C", CA3 = "#D1495B", ...)
highlight_genes <- character(0)  # always labelled in volcano plots
label_top_n <- 15 # label the n most significant proteins per contrast
volcano_xlim <- NULL  # e.g. c(-6, 6); NULL = automatic
volcano_ylim <- NULL # same as x, for y

# Optional: a local_settings.R next to this script overrides any setting above
if (file.exists("local_settings.R")) source("local_settings.R")


# PACKAGES ---------------------------------------------------------------------

suppressPackageStartupMessages({
  library(arrow)
  library(tidyverse)
  library(diann)
  library(Biobase)
  library(vsn)
  library(limma)
  library(pheatmap)
  library(ggrepel)
})

stopifnot(
  "normalisation steps must be 'vsn' and/or 'median'" = all(normalisation %in% c("vsn", "median")),
  "block_method must be 'random' or 'fixed'" = block_method %in% c("random", "fixed")
)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


# PLOT PARAMS ------------------------------------------------------------------

# Every plot stored for the PDF, and if not requested then printed in R studio
plots <- list()

# Will keep plot dimensions equal and prevent stretching where relevant
draw_plot <- function(p, square = FALSE) {
  grid::grid.newpage()
  if (square) {
    grid::pushViewport(grid::viewport(width = grid::unit(1, "snpc"),
                                      height = grid::unit(1, "snpc")))
  }
  if (inherits(p, "pheatmap")) {
    grid::grid.draw(p$gtable)
  } else {
    print(p, newpage = FALSE)
  }
  if (square) grid::popViewport()
}

show_plot <- function(p, square = FALSE) {
  # adds to the `plots` list outside the function
  plots[[length(plots) + 1]] <<- list(plot = p, square = square)
  if (!generate_pdf) draw_plot(p, square)
  invisible(p)
}

# rotated sample names for plots with one bar/box per sample
sample_axis <- theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))


# META -------------------------------------------------------------------------

runs <- open_dataset(report_file) %>% distinct(Run) %>% collect() %>% pull(Run) %>% sort()

make_metadata_template <- function(runs, run_name_fields) {
  meta <- tibble(sample_id = runs)
  if (length(run_name_fields) > 0) {
    meta <- separate_wider_delim(
      meta, sample_id, delim = "_", names = run_name_fields,
      too_few = "align_start", too_many = "drop", cols_remove = FALSE
    )
  }
  for (col in c("group", "replicate", "batch", "date", "injection")) {
    if (!col %in% names(meta)) meta[[col]] <- NA_character_
  }
  meta %>%
    mutate(
      label = if_else(is.na(group) | is.na(replicate), NA_character_,
                      paste(group, replicate, sep = "_")),
      batch = coalesce(batch, date),
      injection_order = suppressWarnings(as.integer(injection)),
      exclude = FALSE
    ) %>%
    select(sample_id, label, group, replicate, batch, injection_order, exclude,
           everything(), -injection) %>%
    arrange(injection_order, sample_id)
}

read_metadata <- function(metadata_file, runs) {
  meta <- read_delim(metadata_file, delim = NULL, show_col_types = FALSE,
                     col_types = cols(.default = col_character()))
  
  missing_cols <- setdiff(c("sample_id", "label", "group"), names(meta))
  if (length(missing_cols) > 0) stop("metadata is missing columns: ", toString(missing_cols))
  if (!"exclude" %in% names(meta)) meta$exclude <- NA_character_
  
  missing_runs <- setdiff(runs, meta$sample_id)
  bad_exclude  <- !is.na(meta$exclude) & is.na(as.logical(meta$exclude))
  excluded <- meta$label[coalesce(as.logical(meta$exclude), FALSE)]
  if (length(excluded) > 0) {
    message("excluding ", length(excluded), " sample(s): ", toString(excluded))
  }
  
  meta <- meta %>%
    mutate(exclude = coalesce(as.logical(exclude), FALSE)) %>%
    filter(!exclude, sample_id %in% runs)
  
  # collect all problems at once
  problems <- c(
    if (length(missing_runs) > 0) paste("runs not in the metadata:", toString(missing_runs)),
    if (any(bad_exclude)) "exclude must be TRUE, FALSE or empty",
    if (anyNA(meta$label) || any(meta$label == "", na.rm = TRUE)) "empty labels",
    if (anyDuplicated(meta$label) > 0) "duplicated labels",
    if (anyNA(meta$group) || any(meta$group == "", na.rm = TRUE)) "empty groups",
    if (any(make.names(meta$group) != meta$group, na.rm = TRUE))
      "group names must start with a letter and contain only letters, numbers, '.' or '_'"
  )
  if (length(problems) > 0) stop("metadata problems:\n- ", paste(problems, collapse = "\n- "))
  meta
}

if (!file.exists(metadata_file)) {
  write_csv(make_metadata_template(runs, run_name_fields), metadata_file)
  stop("Metadata template written to ", metadata_file,
       "\nCheck it (label, group, exclude, ...), save it, and run again from this section.")
}


metadata <- read_metadata(metadata_file, runs)

# check the design settings against the metadata
missing_design <- setdiff(c(covariates, block), names(metadata))
if (length(missing_design) > 0) stop("design columns not in metadata: ", toString(missing_design))
for (col in c(covariates, block)) {
  values <- metadata[[col]]
  if (anyNA(values) || any(values == "") || n_distinct(values) < 2) {
    stop("design column '", col, "' needs a value for every sample and at least 2 different values")
  }
}
missing_groups <- setdiff(unlist(contrasts), metadata$group)
if (length(missing_groups) > 0) stop("contrast groups not in metadata: ", toString(missing_groups))

group_levels <- if (is.null(group_order)) unique(metadata$group) else group_order
if (!all(metadata$group %in% group_levels)) stop("group_order must list every group in the metadata")
group_levels <- intersect(group_levels, metadata$group)  # drop groups with no included samples
metadata <- metadata %>% arrange(factor(group, levels = group_levels), label)

# ggsci npg palette has 10 colours, falls back to ggplot as needed
palette_colors <- function(n) {
  if (n <= 10) return(ggsci::pal_npg()(n))
  message(n, " levels: more than the 10 npg colours, using ggplot default")
  scales::hue_pal()(n)
}

if (is.null(group_colors)) {
  group_colors <- setNames(palette_colors(length(group_levels)), group_levels)
}
stopifnot("group_colors must cover every group" = all(group_levels %in% names(group_colors)))

message(nrow(metadata), " samples in ", length(group_levels), " groups: ",
        toString(group_levels))


# PROTEIN ROLL UP (MaxLFQ) -----------------------------------------------------

protein_cache <- file.path(output_dir, "protein_intensities_raw.csv")

# the cache is only reused if it was made from exactly the included runs
cache_matches <- file.exists(protein_cache) && setequal(
  setdiff(names(read_csv(protein_cache, n_max = 0, show_col_types = FALSE)),
          c("Protein.ID", "Genes")),
  metadata$sample_id
)

if (!use_cached_proteins || !cache_matches) {
  message("rolling up precursors to proteins (MaxLFQ) for ", nrow(metadata), " runs...")
  included_runs <- metadata$sample_id  # excluded runs are left out of MaxLFQ entirely
  precursors <- open_dataset(report_file) %>%
    filter(Run %in% included_runs,
           Q.Value <= q_value, PG.Q.Value <= pg_q_value,
           Global.PG.Q.Value <= global_pg_q_value) %>%
    select(Run, Protein.Group, Genes, Precursor.Id, Precursor.Normalised) %>%
    collect()
  
  protein_matrix <- log2(diann_maxlfq(
    precursors, sample.header = "Run", group.header = "Protein.Group",
    id.header = "Precursor.Id", quantity.header = "Precursor.Normalised"
  ))
  protein_matrix[is.infinite(protein_matrix)] <- NA
  
  genes <- precursors %>% distinct(Protein.Group, .keep_all = TRUE) %>% select(Protein.Group, Genes)
  
  as.data.frame(protein_matrix) %>%
    rownames_to_column("Protein.ID") %>%
    left_join(genes, by = c("Protein.ID" = "Protein.Group")) %>%
    relocate(Protein.ID, Genes) %>%
    filter(!grepl(contaminant_protein_pattern, Protein.ID, ignore.case = TRUE),
           !grepl(contaminant_gene_pattern, Genes, ignore.case = TRUE)) %>%
    write_csv(protein_cache)
}

# columns renamed from run names to sample labels
proteins <- read_csv(protein_cache, show_col_types = FALSE) %>%
  select(Protein.ID, Genes, all_of(setNames(metadata$sample_id, metadata$label)))



# BUILD EXPRESSIONSET ----------------------------------------------------------

build_eset <- function(proteins, metadata) {
  pheno <- as.data.frame(metadata)
  rownames(pheno) <- pheno$label
  
  mat <- as.matrix(proteins[, pheno$label])
  rownames(mat) <- proteins$Protein.ID
  
  feat <- as.data.frame(proteins[, c("Protein.ID", "Genes")])
  rownames(feat) <- feat$Protein.ID
  
  ExpressionSet(assayData = mat, phenoData = AnnotatedDataFrame(pheno),
                featureData = AnnotatedDataFrame(feat))
}

raw_eset <- build_eset(proteins, metadata)


# FILTERING --------------------------------------------------------------------

# values set to NA when a protein is quantified in fewer than min_presence
# proteins with no values left are dropped
filter_by_presence <- function(eset, groups, min_presence) {
  mat <- exprs(eset)
  for (g in unique(groups)) {
    in_group <- groups == g
    present <- rowMeans(!is.na(mat[, in_group, drop = FALSE]))
    mat[present < min_presence, in_group] <- NA
  }
  exprs(eset) <- mat
  eset[rowSums(!is.na(mat)) > 0, ]
}

filtered_eset <- filter_by_presence(raw_eset, metadata$group, min_presence)
message(nrow(filtered_eset), " of ", nrow(raw_eset), " proteins kept after the presence filter")


# NORMALISATION -----------------------------------------------------------

# steps are applied in order, e.g. c("vsn", "median")
normalise_matrix <- function(mat, steps) {
  for (step in steps) {
    if (step == "vsn") {
      mat <- normalizeVSN(2^mat)
    } else if (step == "median") {
      # shift each sample so that median matches median of all samples
      sample_medians <- apply(mat, 2, median, na.rm = TRUE)
      mat <- sweep(mat, 2, sample_medians - median(sample_medians))
    }
  }
  mat
}

norm_eset <- filtered_eset
exprs(norm_eset) <- normalise_matrix(exprs(filtered_eset), normalisation)
norm_label <- if (length(normalisation) > 0) paste(normalisation, collapse = " + ") else "none"

# non-imputed values for QC and per-contrast filter in DE
observed <- !is.na(exprs(norm_eset))


# QC & OUTLIER INSPECTION ------------------------------------------------------

to_long <- function(mat, metadata) {
  as.data.frame(mat) %>%
    rownames_to_column("Protein.ID") %>%
    pivot_longer(-Protein.ID, names_to = "label", values_to = "intensity") %>%
    left_join(select(metadata, label, group), by = "label") %>%
    mutate(label = factor(label, levels = metadata$label))
}

plot_intensity_boxplots <- function(mat, metadata, colors, title) {
  to_long(mat, metadata) %>%
    filter(!is.na(intensity)) %>%
    ggplot(aes(label, intensity, fill = group)) +
    geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.2) +
    scale_fill_manual(values = colors, breaks = names(colors)) +
    theme_bw(base_size = 10) + sample_axis +
    labs(title = title, x = NULL, y = "log2 intensity")
}

plot_pca <- function(mat, metadata, color_by, colors = NULL, title = "PCA") {
  complete <- mat[complete.cases(mat), , drop = FALSE]
  pca <- prcomp(t(complete))
  var_exp <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  
  pca_df <- tibble(label = colnames(complete), PC1 = pca$x[, 1], PC2 = pca$x[, 2]) %>%
    left_join(metadata, by = "label") %>%
    mutate(colour = as.character(.data[[color_by]]))
  
  p <- ggplot(pca_df, aes(PC1, PC2, colour = colour)) +
    geom_point(size = 3, alpha = 0.8) +
    geom_text_repel(aes(label = label), size = 2.5, max.overlaps = 20, show.legend = FALSE) +
    theme_bw(base_size = 10) +
    theme(aspect.ratio = 1, legend.position = "bottom") +
    labs(title = sprintf("%s (n = %d proteins quantified in all samples)", title, nrow(complete)),
         x = sprintf("PC1 (%.1f%%)", var_exp[1]), y = sprintf("PC2 (%.1f%%)", var_exp[2]),
         colour = color_by)
  if (!is.null(colors)) p <- p + scale_colour_manual(values = colors, breaks = names(colors))
  p
}

## Quantified proteins per sample
count_df <- bind_rows(
  tibble(label = colnames(raw_eset), n = colSums(!is.na(exprs(raw_eset))),
         stage = "quantified"),
  tibble(label = colnames(norm_eset), n = colSums(observed),
         stage = "after presence filter")
) %>%
  left_join(select(metadata, label, group), by = "label") %>%
  mutate(label = factor(label, levels = metadata$label),
         stage = factor(stage, levels = c("quantified", "after presence filter")))

show_plot(
  ggplot(count_df, aes(label, n, fill = group)) +
    geom_col() +
    facet_wrap(~stage) +
    scale_fill_manual(values = group_colors, breaks = group_levels) +
    theme_bw(base_size = 10) + sample_axis +
    labs(title = "Quantified proteins per sample", x = NULL, y = "proteins")
)

## Intensity distributions
show_plot(plot_intensity_boxplots(exprs(filtered_eset), metadata, group_colors,
                                  "Intensities before normalisation"))
show_plot(plot_intensity_boxplots(exprs(norm_eset), metadata, group_colors,
                                  paste("Intensities after normalisation:", norm_label)))

shared_mat <- exprs(norm_eset)[complete.cases(exprs(norm_eset)), , drop = FALSE]
show_plot(plot_intensity_boxplots(shared_mat, metadata, group_colors,
                                  sprintf("Normalised, proteins in all samples (n = %d)",
                                          nrow(shared_mat))))

## Mean-SD (VSN only)
if ("vsn" %in% normalisation) {
  show_plot(
    meanSdPlot(vsn2(2^exprs(filtered_eset)), plot = FALSE)$gg +
      theme_bw(base_size = 10) +
      labs(title = "VSN mean-SD plot", x = "rank(mean)", y = "standard deviation"),
    square = TRUE
  )
}

## CVs per group (linear scale)
cv_df <- to_long(2^exprs(norm_eset), metadata) %>%
  group_by(Protein.ID, group) %>%
  summarise(cv = 100 * sd(intensity, na.rm = TRUE) / mean(intensity, na.rm = TRUE),
            .groups = "drop") %>%
  filter(is.finite(cv)) %>%
  mutate(group = factor(group, levels = group_levels))

# view up to the 99th percentile CV, plus headroom
cv_upper <- quantile(cv_df$cv, 0.99)
cv_medians <- cv_df %>%
  group_by(group) %>%
  summarise(median_cv = median(cv), top = max(cv), .groups = "drop") %>%
  mutate(label_y = pmin(top, cv_upper) + 0.03 * cv_upper)

show_plot(
  ggplot(cv_df, aes(group, cv, fill = group)) +
    geom_violin(scale = "width", alpha = 0.8) +
    geom_boxplot(width = 0.15, outlier.shape = NA) +
    geom_text(data = cv_medians, aes(x = group, y = label_y, label = sprintf("%.1f%%", median_cv)),
              inherit.aes = FALSE, vjust = 0, size = 3.2) +
    scale_fill_manual(values = group_colors, breaks = group_levels) +
    coord_cartesian(ylim = c(0, cv_upper * 1.15)) +
    theme_bw(base_size = 10) +
    theme(legend.position = "none") +
    labs(title = "CVs per group", subtitle = "numbers: median CV", x = NULL, y = "CV (%)")
)

## PCA
show_plot(plot_pca(exprs(norm_eset), metadata, "group", group_colors, "PCA by group"),
          square = TRUE)
for (col in unique(c("batch", block))) {
  if (col %in% names(metadata) && n_distinct(metadata[[col]], na.rm = TRUE) > 1) {
    col_levels <- sort(unique(na.omit(metadata[[col]])))
    col_colors <- setNames(palette_colors(length(col_levels)), col_levels)
    show_plot(plot_pca(exprs(norm_eset), metadata, col, col_colors, paste("PCA by", col)),
              square = TRUE)
  }
}

## Sample correlation
cor_mat <- cor(exprs(norm_eset), use = "pairwise.complete.obs")

annotation_cols <- unique(c(
  "group",
  if ("batch" %in% names(metadata) && n_distinct(metadata$batch, na.rm = TRUE) > 1) "batch",
  block
))
annotation <- metadata %>%
  select(label, all_of(annotation_cols)) %>%
  mutate(across(everything(), as.character)) %>%
  column_to_rownames("label")

show_plot(pheatmap(
  cor_mat,
  annotation_col = annotation,
  annotation_colors = list(group = group_colors),
  color = colorRampPalette(c("#3b4cc0", "#ffffff", "#b40426"))(100),
  display_numbers = ncol(cor_mat) <= 30, number_format = "%.2f", fontsize_number = 6,
  fontsize = 7, main = "Sample correlation (Pearson, normalised log2 intensities)",
  silent = TRUE), 
  square = TRUE)


# IMPUTATION -------------------------------------------------------------------

# downshifted normal per sample (Perseus-style)
impute_downshift <- function(mat, shift, scale, seed) {
  set.seed(seed)
  for (j in seq_len(ncol(mat))) {
    missing <- is.na(mat[, j])
    m <- mean(mat[, j], na.rm = TRUE)
    s <- sd(mat[, j], na.rm = TRUE)
    mat[missing, j] <- rnorm(sum(missing), mean = m - shift * s, sd = scale * s)
  }
  mat
}

de_eset <- norm_eset
if (impute) {
  exprs(de_eset) <- impute_downshift(exprs(norm_eset), impute_shift, impute_scale, impute_seed)
  
  show_plot(
    tibble(intensity = as.vector(exprs(de_eset)),
           value = if_else(as.vector(observed), "observed", "imputed")) %>%
      ggplot(aes(intensity, fill = value)) +
      geom_histogram(bins = 80, alpha = 0.6, position = "identity") +
      theme_bw(base_size = 10) +
      labs(title = "Observed and imputed values", x = "log2 intensity", y = "count", fill = NULL)
  )
}


# DIFFERENTIAL EXPRESSION ------------------------------------------------------

design_data <- metadata %>%
  mutate(group = factor(group, levels = group_levels),
         across(all_of(c(covariates, block)), factor))
stopifnot(identical(design_data$label, colnames(de_eset)))

fixed_terms <- c(covariates, if (!is.null(block) && block_method == "fixed") block)
design <- model.matrix(reformulate(c("0 + group", fixed_terms)), data = design_data)
colnames(design) <- sub("^group", "", colnames(design))
if (!is.fullrank(design)) stop("design is not full rank - check covariates and block against groups")

if (!is.null(block) && block_method == "random") {
  corfit <- duplicateCorrelation(de_eset, design, block = design_data[[block]])
  message("consensus correlation within ", block, ": ",
          round(corfit$consensus.correlation, 3))
  fit <- lmFit(de_eset, design, block = design_data[[block]],
               correlation = corfit$consensus.correlation)
} else {
  fit <- lmFit(de_eset, design)
}

contrast_names <- map_chr(contrasts, \(x) paste(x, collapse = "_vs_"))
contrast_matrix <- makeContrasts(contrasts = map_chr(contrasts, \(x) paste(x, collapse = " - ")),
                                 levels = design)
colnames(contrast_matrix) <- contrast_names
fit2 <- eBayes(contrasts.fit(fit, contrast_matrix))

log2_fc_threshold <- log2(fc_threshold)

de_results <- map2(contrasts, contrast_names, \(groups, name) {
  in_1 <- metadata$group == groups[1]
  in_2 <- metadata$group == groups[2]
  n_obs_1 <- rowSums(observed[, in_1, drop = FALSE])
  n_obs_2 <- rowSums(observed[, in_2, drop = FALSE])
  
  # without imputation both groups need real values, with imputation one is enough
  keep <- if (impute) {
    pmax(n_obs_1, n_obs_2) >= min_values_per_group
  } else {
    n_obs_1 >= min_values_per_group & n_obs_2 >= min_values_per_group
  }
  
  topTable(fit2, coef = name, number = Inf, sort.by = "none") %>%
    mutate(n_observed_1 = n_obs_1, n_observed_2 = n_obs_2,
           n_imputed_1 = if (impute) sum(in_1) - n_obs_1 else 0,
           n_imputed_2 = if (impute) sum(in_2) - n_obs_2 else 0) %>%
    filter(keep) %>%
    mutate(
      adj_pvalue = p.adjust(P.Value, method = "BH"),  # BH per contrast
      regulation = case_when(
        adj_pvalue < fdr & logFC >  log2_fc_threshold ~ paste("higher in", groups[1]),
        adj_pvalue < fdr & logFC < -log2_fc_threshold ~ paste("higher in", groups[2]),
        .default = "not significant"
      ),
      is_highlighted = !is.na(Genes) & Genes %in% highlight_genes,
      contrast = name
    ) %>%
    select(contrast, Protein.ID, Genes, log2FC = logFC, AveExpr, t, pvalue = P.Value,
           adj_pvalue, B, regulation, n_observed_1, n_observed_2, n_imputed_1, n_imputed_2,
           is_highlighted) %>%
    as_tibble()
}) %>%
  set_names(contrast_names)

de_results_all <- bind_rows(de_results)
print(count(de_results_all, contrast, regulation))


# VOLCANO PLOTS ----------------------------------------------------------------

plot_volcano <- function(results, groups, fdr, log2_fc_threshold, label_top_n,
                         xlim = NULL, ylim = NULL) {
  up_1 <- paste("higher in", groups[1])
  up_2 <- paste("higher in", groups[2])
  
  top_hits <- results %>%
    filter(regulation != "not significant") %>%
    slice_min(adj_pvalue, n = label_top_n, with_ties = FALSE) %>%
    pull(Protein.ID)
  
  plot_data <- results %>%
    mutate(label = if_else(is_highlighted | Protein.ID %in% top_hits, Genes, NA_character_))
  
  ggplot(plot_data, aes(log2FC, -log10(adj_pvalue), colour = regulation)) +
    geom_vline(xintercept = c(-1, 1) * log2_fc_threshold,
               linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_hline(yintercept = -log10(fdr), linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_point(size = 1.2, alpha = 0.6) +
    geom_point(data = filter(plot_data, is_highlighted),
               shape = 21, size = 3, stroke = 0.6, colour = "black") +
    geom_text_repel(aes(label = label), size = 3, max.overlaps = 30, min.segment.length = 0,
                    na.rm = TRUE, show.legend = FALSE, colour = "black") +
    scale_colour_manual(values = setNames(c("#d62728", "#2166ac", "grey75"),
                                          c(up_1, up_2, "not significant"))) +
    coord_cartesian(xlim = xlim, ylim = ylim) +
    theme_bw(base_size = 10) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank()) +
    labs(title = paste(groups[1], "vs", groups[2]),
         x = sprintf("log2 fold change (%s / %s)", groups[1], groups[2]),
         y = "-log10(adjusted p)", colour = NULL)
}

for (i in seq_along(contrasts)) {
  show_plot(plot_volcano(de_results[[i]], contrasts[[i]], fdr, log2_fc_threshold,
                         label_top_n, volcano_xlim, volcano_ylim))
}


# OUTPUTS ----------------------------------------------------------------------

export_intensities <- function(eset) {
  cbind(fData(eset)[, c("Protein.ID", "Genes")], as.data.frame(exprs(eset)))
}

write_csv(export_intensities(norm_eset), file.path(output_dir, "protein_intensities.csv"))
if (impute) {
  write_csv(export_intensities(de_eset), file.path(output_dir, "protein_intensities_imputed.csv"))
}
write_csv(de_results_all, file.path(output_dir, "de_results.csv"))

if (generate_pdf) {
  pdf_file <- file.path(output_dir, "analysis_plots.pdf")
  pdf(pdf_file, width = 11, height = 7)
  walk(plots, \(x) draw_plot(x$plot, x$square))
  invisible(dev.off())
  message("plots saved to ", pdf_file)
}

writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))
message("done: results in ", output_dir)

# END OF SCRIPT ----------------------------------------------------------------
