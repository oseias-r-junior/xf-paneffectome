#!/usr/bin/env Rscript
# Figure 1, Panel B — circular phylogeny with candidate-localisation rings (scripted version).
#
# Consumes exactly the same numbers as the iTOL route: figures/fig1_panelB_counts.tsv, written by
# 09_prepare_itol_datasets.py. Run that first. Keeping one source of truth means the scripted and
# the iTOL figures cannot silently disagree.
#
#   Rscript scripts/fig1_pangenome/09b_circular_tree_ggtree.R \
#       --tree trees/core_conservative_masked.treefile \
#       --counts figures/fig1_panelB_counts.tsv \
#       --out figures/fig1_panel_B_tree
#
# RUN IT ON THE CLUSTER. Easiest route, no system R needed:
#   micromamba create -y -n xf_r -c conda-forge -c bioconda \
#       r-base r-ggplot2 r-dplyr r-tidyr r-optparse bioconductor-ggtree \
#       bioconductor-ggtreeextra bioconductor-treeio
#   micromamba activate xf_r
#   cd $PROJECT_DIR && Rscript scripts/fig1_pangenome/09b_circular_tree_ggtree.R
# Add `xfenv r` support by appending r to the case list in scripts/ccast_env.sh if you use it often.
#
# NOT EXECUTED during development — R was unavailable in the authoring environment, so treat the
# first run as a debugging session rather than a finished product. The data it reads is verified;
# the plotting calls are not.
#
# --ring-style heatmap (default) matches the iTOL figure: fixed-width bands whose fill encodes
# magnitude, so the tree keeps its area. --ring-style bar reproduces the stacked-bar version.

suppressPackageStartupMessages({
  library(optparse); library(ggplot2); library(dplyr)
  library(treeio); library(ggtree); library(ggtreeExtra)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--tree",   type = "character", default = "trees/core_conservative_masked.treefile"),
  make_option("--counts", type = "character", default = "figures/fig1_panelB_counts.tsv"),
  make_option("--out",    type = "character", default = "figures/fig1_panel_B_tree"),
  make_option("--label-strains", action = "store_true", default = TRUE,
              help = "Show readable strain names instead of accessions at the tips."),
  make_option("--bootstrap-cutoff", type = "double", default = 95,
              help = "Only draw support values at or above this [default %default]."),
  make_option("--ring-style", type = "character", default = "heatmap",
              help = "heatmap (default) or bar."),
  make_option("--normalised", action = "store_true", default = TRUE,
              help = "Use candidates per 1,000 genes rather than raw counts. Raw counts correlate
                      with genome gene content at r = 0.93, so they largely plot genome size.")
)))

stopifnot(file.exists(opt$tree), file.exists(opt$counts))

tree   <- read.newick(opt$tree)
counts <- read.delim(opt$counts, stringsAsFactors = FALSE)

# --- sanity check: tips must match the annotation table -------------------------------------
tips    <- tree$tip.label
missing <- setdiff(tips, counts$accession)
extra   <- setdiff(counts$accession, tips)
message(sprintf("Tips: %d | annotated: %d | tips without data: %d | data without a tip: %d",
                length(tips), sum(tips %in% counts$accession), length(missing), length(extra)))
if (length(missing) > 0) {
  message("  e.g. ", paste(head(missing, 5), collapse = ", "))
  stop("Some tips have no annotation. The tree and the count table describe different genome sets.")
}

# Optionally relabel tips with readable strain names.
if (isTRUE(opt$`label-strains`)) {
  lut <- setNames(counts$strain, counts$accession)
  tree$tip.label <- unname(lut[tree$tip.label])
  counts$key <- counts$strain
} else {
  counts$key <- counts$accession
}

CLASSES <- c(Chloroplast = "#2a9d8f", Nucleus = "#457b9d", Mitochondria = "#e63946")
cols <- if (isTRUE(opt$normalised)) paste0(names(CLASSES), "_per1k") else names(CLASSES)
stopifnot(all(cols %in% names(counts)))

long <- counts |>
  select(key, all_of(cols)) |>
  tidyr::pivot_longer(-key, names_to = "localisation", values_to = "n") |>
  mutate(localisation = factor(sub("_per1k$", "", localisation), levels = names(CLASSES)))

p <- ggtree(tree, layout = "circular", size = 0.25, branch.length = "branch.length") +
  geom_point2(aes(subset = (!isTip & as.numeric(label) >= opt$`bootstrap-cutoff`)),
              size = 0.6, colour = "grey30") +
  geom_tiplab(size = 1.5, offset = 0.002, align = TRUE, linesize = 0.1)

unit <- if (isTRUE(opt$normalised)) "per 1,000 genes" else "raw count"

if (opt$`ring-style` == "heatmap") {
  # Fixed-width bands; fill encodes magnitude. Keeps the tree from being squeezed into the middle,
  # which is what the proportional bars did.
  p <- p + geom_fruit(
    data = long, geom = geom_tile,
    mapping = aes(y = key, x = localisation, fill = n),
    pwidth = 0.16, offset = 0.12, colour = NA) +
    scale_fill_gradientn(colours = c("#ffffcc", "#fd8d3c", "#800026"),
                         name = paste0("Candidates\n", unit))
} else {
  p <- p + geom_fruit(
    data = long, geom = geom_col,
    mapping = aes(y = key, x = n, fill = localisation),
    pwidth = 0.38, offset = 0.14, orientation = "y", stat = "identity") +
    scale_fill_manual(values = CLASSES, name = paste0("Localisation (", unit, ")"))
}

ggsave(paste0(opt$out, ".svg"), p, width = 11, height = 11)
ggsave(paste0(opt$out, ".pdf"), p, width = 11, height = 11)
ggsave(paste0(opt$out, ".png"), p, width = 11, height = 11, dpi = 300)
message("Saved ", opt$out, ".{svg,pdf,png}")

# If ggtreeExtra is unavailable, the fallback is gheatmap() from ggtree alone:
#   m <- as.data.frame(counts[, names(CLASSES)]); rownames(m) <- counts$key
#   gheatmap(p, m, width = 0.3, colnames_angle = 90, font.size = 2)
# That renders the counts as a single-scale heatmap rather than per-class bars — acceptable, but
# the three classes then share one colour scale, which reads less clearly.
