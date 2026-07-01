# Heatmap of infant and maternal species and pathways (Fig 1C)
# Last update date: 6/7/2026
# log2 transformed

rm(list = ls())

setwd("/Users/wm897/Dropbox (Partners HealthCare)/MGH/AC/AC/Lisa Bebell/")

library(data.table)
library(dplyr)
library(tidyr)
library(grid)
library(ggpubr)
library(gridExtra)
library(vegan)
library(ggsci)
library(ComplexHeatmap)
library(circlize)
library(ggforce)
library(viridis)
library(RColorBrewer)

## ----------------------------
## Read data
## ----------------------------

## Infant species
species <- read.csv("./mgx/stool/data/Uganda_species_filtered.csv",
                    check.names = FALSE)
rownames(species) <- species$id
species <- species[, -1]

## Maternal species
rsdata <- read.csv("./mgx/full_rectal_swab/data/Uganda_rectal_swab_species_filtered_nonSGB_168.csv",
                   check.names = FALSE)
rownames(rsdata) <- rsdata$id
rsdata <- rsdata[, -1]

## Infant pathways
infant_path <- read.csv("./mgx/stool/data/Uganda_path_filtered.csv",
                        check.names = FALSE)
rownames(infant_path) <- infant_path$id
infant_path <- infant_path[, -1]

## Maternal pathways
rs_path <- read.csv("./mgx/full_rectal_swab/data/Uganda_rectal_swab_path_filtered.csv",
                    check.names = FALSE)
rownames(rs_path) <- rs_path$id
rs_path <- rs_path[, -1]

## Metadata
metadata <- read.csv("./mgx/stool/data/Uganda_metadata_168.csv",
                     check.names = FALSE)

enterotype_wm <- read.csv("./mgx/stool/data/enterotype_wm.csv",
                          check.names = FALSE)

metadata <- merge(metadata, enterotype_wm, by = "id")
rownames(metadata) <- metadata$id

meta <- metadata %>%
  select(id, hivstatus, enterotype_wm)

colnames(meta)[colnames(meta) == "hivstatus"] <- "HIV status"
colnames(meta)[colnames(meta) == "enterotype_wm"] <- "Cluster"

rownames(meta) <- meta$id

## ----------------------------
## Keep common samples
## ----------------------------

common_ids <- Reduce(
  intersect,
  list(
    rownames(species),
    rownames(rsdata),
    rownames(infant_path),
    rownames(rs_path),
    rownames(meta)
  )
)

species <- species[common_ids, , drop = FALSE]
rsdata <- rsdata[common_ids, , drop = FALSE]
infant_path <- infant_path[common_ids, , drop = FALSE]
rs_path <- rs_path[common_ids, , drop = FALSE]
meta <- meta[common_ids, , drop = FALSE]

## ----------------------------
## Order samples by HIV status, then cluster
## ----------------------------

meta$`HIV status` <- factor(meta$`HIV status`,
                            levels = c("Negative", "Positive"))

meta$Cluster <- factor(meta$Cluster)

ordered_ids <- order(meta$`HIV status`)

meta <- meta[ordered_ids, , drop = FALSE]
species <- species[rownames(meta), , drop = FALSE]
rsdata <- rsdata[rownames(meta), , drop = FALSE]
infant_path <- infant_path[rownames(meta), , drop = FALSE]
rs_path <- rs_path[rownames(meta), , drop = FALSE]

## ----------------------------
## Annotation colors
## ----------------------------

hiv_colors <- c("Negative" = "#0072B2",
                "Positive" = "#D55E00")

col_ha <- HeatmapAnnotation(
  "HIV status" = meta$`HIV status`,
  col = list(
    "HIV status" = hiv_colors
  ),
  annotation_name_gp = gpar(fontsize = 9)
)

## ----------------------------
## Helper functions
## ----------------------------

clean_pathway_names <- function(x) {
  x |>
    gsub("\\.\\.", " ", x = _) |>
    gsub("\\.", " ", x = _) |>
    gsub(" +", " ", x = _) |>
    gsub("[[:space:]]+$", "", x = _)
}

topN_heatmat_log2 <- function(mat, n = 20, pseudocount = 1e-6) {
  mat <- as.data.frame(mat)
  mat[] <- lapply(mat, as.numeric)
  rownames(mat) <- rownames(mat)
  
  mns <- colMeans(mat, na.rm = TRUE)
  top_features <- names(sort(mns, decreasing = TRUE))[seq_len(min(n, length(mns)))]
  
  top <- mat[, top_features, drop = FALSE]
  
  t(log2(as.matrix(top) + pseudocount))
}

## ----------------------------
## Create top 20 log2 matrices
## ----------------------------

inf_species_top20 <- topN_heatmat_log2(species, 20)
mat_species_top20 <- topN_heatmat_log2(rsdata, 20)

inf_path_top20 <- topN_heatmat_log2(infant_path, 20)
mat_path_top20 <- topN_heatmat_log2(rs_path, 20)

rownames(inf_path_top20) <- clean_pathway_names(rownames(inf_path_top20))
rownames(mat_path_top20) <- clean_pathway_names(rownames(mat_path_top20))

## ----------------------------
## Sequential color scales
## ----------------------------

species_vals <- c(as.vector(inf_species_top20),
                  as.vector(mat_species_top20))

path_vals <- c(as.vector(inf_path_top20),
               as.vector(mat_path_top20))

species_breaks <- quantile(
  species_vals,
  probs = c(0.01, 0.25, 0.50, 0.75, 0.99),
  na.rm = TRUE
)

path_breaks <- quantile(
  path_vals,
  probs = c(0.01, 0.25, 0.50, 0.75, 0.99),
  na.rm = TRUE
)

col_fun_species <- colorRamp2(
  species_breaks,
  viridis(5)
)

col_fun_path <- colorRamp2(
  path_breaks,
  viridis(5)
)

## ----------------------------
## Heatmap function
## ----------------------------

make_abund_heatmap <- function(mat, title, col_fun, show_annotation = FALSE) {
  is_pathway <- grepl("pathway", title, ignore.case = TRUE)
  Heatmap(
    mat,
    name = ifelse(is_pathway, "Pathway abundance", "Species abundance"),
    col = col_fun,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    
    width = unit(ncol(mat) * 3, "mm"),
    height = unit(nrow(mat) * 3, "mm"),
    
    ## separates HIV groups but clusters within each group
    column_split = meta$`HIV status`,
    cluster_column_slices = FALSE,
    
    show_column_names = FALSE,
    show_row_names = TRUE,
    row_names_side = "right",
    row_names_gp = gpar(fontsize = 7),
    
    top_annotation = if (show_annotation) col_ha else NULL,
    
    row_title = title,
    row_title_side = "left",
    row_title_gp = gpar(fontsize = 12, fontface = "bold"),
    
    heatmap_legend_param = list(
      direction = "horizontal",
      title = ifelse(grepl("pathways", title),
                     "Pathway abundance\nlog2(relative abundance)",
                     "Species abundance\nlog2(relative abundance)")
    )
  )
}

## ----------------------------
## Build heatmaps
## ----------------------------

ht_infant_species <- make_abund_heatmap(
  inf_species_top20,
  "Infant top species",
  col_fun_species,
  show_annotation = TRUE
)

ht_infant_path <- make_abund_heatmap(
  inf_path_top20,
  "Infant top pathways",
  col_fun_path
)

ht_maternal_species <- make_abund_heatmap(
  mat_species_top20,
  "Maternal top species",
  col_fun_species
)

ht_maternal_path <- make_abund_heatmap(
  mat_path_top20,
  "Maternal top pathways",
  col_fun_path
)

## ----------------------------
## Draw and save
## ----------------------------

pdf(
  "./mgx/stool/results/pcoa/heatmap_top20_all_log2_clustered.pdf",
  width = 28,
  height = 20,
  useDingbats = FALSE
)

draw(
  ht_infant_species %v%
    ht_infant_path %v%
    ht_maternal_species %v%
    ht_maternal_path,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom",
  merge_legend = FALSE,
  padding = unit(c(2, 2, 2, 12), "mm")
)

dev.off()