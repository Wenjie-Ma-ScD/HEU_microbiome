rm(list=ls())
getwd()
setwd("/Users/wm897/Dropbox (Partners HealthCare)/MGH/AC/AC/Lisa Bebell/")

# Define a custom theme for Nature-style plots
theme_nature <- function(base_size = 16, base_family = "") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      axis.line = element_line(colour = "black", linewidth = 0.6),
      axis.ticks = element_line(colour = "black", linewidth = 0.6),
      axis.text = element_text(size = base_size * 0.9, color = "black"),
      axis.title = element_text(size = base_size, color = "black"),
      plot.title = element_text(size = base_size * 1.2, face = "bold", hjust = 0.5),
      #panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "lightgray",   # << change facet background here
                                      color = "black"),
      legend.position = "none"  # remove legend by default, often redundant
    )
}


library(dplyr)
library(readr)
library(stringr)
library(ggplot2)

## files
dist_file <- "./strain/treeshrink/nGD_treeshrink/t__SGB17256_nGD.tsv"
mapping_file <- "./strain/mappinId.txt"
metadata_file <- "./strain/metadata_for_Etienne.csv"

## read pairwise nGD distances
dist_df <- read_tsv(
  dist_file,
  col_names = c("sample1", "sample2", "distance"),
  show_col_types = FALSE
)

## mapping file: mother sample ID to child/mother pair ID
map_df <- read_tsv(mapping_file, show_col_types = FALSE) %>%
  rename(sm_id = V1, sample_id = V2) %>%
  mutate(
    id = as.integer(id),
    mother_label = paste0(sm_id, "_bowtie2"),
    infant_label = paste0(id, "_0_bowtie2"),
    pair_id = paste0("C", id)
  )

## metadata
meta_df <- read_csv(metadata_file, show_col_types = FALSE) %>%
  mutate(
    id = as.integer(str_remove(as.character(id), "^X")),
    hivstatus = factor(hivstatus, levels = c("Negative", "Positive"))
  ) %>%
  select(id, hivstatus)

map_df <- map_df %>%
  left_join(meta_df, by = "id")

## identify infant-mother distances
plot_df <- dist_df %>%
  mutate(
    sample1_type = ifelse(str_detect(sample1, "^SM-"), "Mother", "Infant"),
    sample2_type = ifelse(str_detect(sample2, "^SM-"), "Mother", "Infant")
  ) %>%
  filter(sample1_type != sample2_type) %>%
  mutate(
    infant_label = ifelse(sample1_type == "Infant", sample1, sample2),
    mother_label = ifelse(sample1_type == "Mother", sample1, sample2),
    infant_id = as.integer(str_remove(infant_label, "_0_bowtie2$"))
  ) %>%
  left_join(
    map_df %>% select(id, pair_id, hivstatus, true_mother_label = mother_label),
    by = c("infant_id" = "id")
  ) %>%
  mutate(
    true_pair = mother_label == true_mother_label
  )

## order child IDs by true-pair distance
true_pairs <- plot_df %>%
  filter(true_pair) %>%
  arrange(desc(distance)) %>%
  mutate(pair_id = factor(pair_id, levels = pair_id))

plot_df <- plot_df %>%
  filter(pair_id %in% true_pairs$pair_id) %>%
  mutate(pair_id = factor(pair_id, levels = levels(true_pairs$pair_id)))

## plot
hiv_colors <- c("#0072B2", "#D55E00")
p <- ggplot(plot_df, aes(x = pair_id, y = distance)) +
  geom_boxplot(
    aes(fill = hivstatus),
    outlier.shape = NA,
    width = 0.6,
    alpha = 0.75
  ) +
  geom_jitter(
    width = 0.15,
    size = 1.6,
    alpha = 0.25,
    color = "grey30"
  ) +
  geom_line(
    data = true_pairs,
    aes(x = pair_id, y = distance, group = 1),
    color = "black",
    linewidth = 1.1
  ) +
  geom_point(
    data = true_pairs,
    aes(x = pair_id, y = distance),
    shape = 21,
    fill = "white",
    color = "black",
    size = 4,
    stroke = 1.1
  ) +
  scale_fill_manual(
    values = hiv_colors,
    name = "HIV status"
  ) +
  labs(
    title = expression(italic("B. bifidum") ~ "(SGB17256)"),
    x = "Child–Mother ID",
    y = "Phylogenetic distance"
  ) +
  theme_nature() +
  theme(
    legend.position = "top",
    legend.title = element_text(face = "bold")
  )+
  geom_hline(
    yintercept = 0.05,
    linetype = "dashed",
    color = "purple",
    linewidth = 0.6
  )

print(p)

ggsave(
  "./strain/treeshrink/SGB17256_pairwise_distance_plot_treeshrink.png",
  plot = p,
  width = 10,
  height = 7,
  dpi = 300
)