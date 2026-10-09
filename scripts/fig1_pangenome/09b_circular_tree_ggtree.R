# Scriptable alternative to the iTOL workflow in 09_prepare_itol_datasets.py, for a fully
# reproducible (code-based, no manual web session) version of Figure 1B.
# Run on: laptop (r-ggtree, r-ape, r-tidyverse are all in environment_local.yml).

library(ggtree)
library(ape)
library(tidyverse)

tree <- read.tree("final_tree.treefile")

# annotation: one row per tip, columns mitochondria/chloroplast/nucleus/cytosol as 0/1
# build this the same way as 09_prepare_itol_datasets.py's `labels` dict, exported to CSV first:
#   pandas: pd.DataFrame(...).to_csv("figures/tip_localization.csv")
annot <- read_csv("figures/tip_localization.csv")

p <- ggtree(tree, layout = "circular", branch.length = "none")
p <- p %<+% annot

# four concentric rings, one per compartment
p2 <- gheatmap(p, annot %>% column_to_rownames("gene") %>% select(mitochondria),
               offset = 0, width = 0.05, colnames = FALSE, color = NA,
               low = "white", high = "#e63946")
p3 <- gheatmap(p2, annot %>% column_to_rownames("gene") %>% select(chloroplast),
               offset = 0.06, width = 0.05, colnames = FALSE, color = NA,
               low = "white", high = "#2a9d8f")
p4 <- gheatmap(p3, annot %>% column_to_rownames("gene") %>% select(nucleus),
               offset = 0.12, width = 0.05, colnames = FALSE, color = NA,
               low = "white", high = "#457b9d")
p5 <- gheatmap(p4, annot %>% column_to_rownames("gene") %>% select(cytosol),
               offset = 0.18, width = 0.05, colnames = FALSE, color = NA,
               low = "white", high = "#f4a261")

ggsave("figures/fig1_panel_B_circular_tree.svg", p5, width = 10, height = 10)
ggsave("figures/fig1_panel_B_circular_tree.png", p5, width = 10, height = 10, dpi = 300)
