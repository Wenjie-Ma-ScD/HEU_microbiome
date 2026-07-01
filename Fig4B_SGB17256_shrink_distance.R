# SGB17256
# after treeshrink
rm(list=ls())
getwd()
setwd("/Users/wm897/Dropbox (Partners HealthCare)/MGH/AC/AC/Lisa Bebell/")

suppressPackageStartupMessages({
  library(ape)
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(ggtree)
  library(ggtreeExtra)
  library(ggnewscale)
})

library(ggtree)
setwd("/Users/wm897/Dropbox (Partners HealthCare)/MGH/AC/AC/Lisa Bebell/")

mapping_file  <- "./strain/mappinId.txt"
metadata_file <- "./strain/metadata_for_Etienne.csv"
tree_file     <- "./strain/treeshrink/treeshrink_output/t__SGB17256/output.tre"
dist_file <- "./strain/treeshrink/nGD_treeshrink/t__SGB17256_nGD.tsv"
transmission_threshold <- 0.05

map_df <- read_tsv(mapping_file, show_col_types = FALSE) %>%
  rename(sm_id = V1, sample_id = V2) %>%
  mutate(
    id = as.integer(id),
    cid = paste0("C", id),
    mid = paste0("M", id),
    label = paste0(sm_id, "_bowtie2")
  )

meta_df <- read_csv(metadata_file, show_col_types = FALSE) %>%
  mutate(
    id = as.integer(str_remove(as.character(id), "^X")),
    age_ring = suppressWarnings(as.numeric(age_final)),
    hiv_ring = case_when(
      is.na(hivstatus) ~ NA_character_,
      str_to_lower(hivstatus) %in% c("negative", "neg", "0") ~ "Negative",
      str_to_lower(hivstatus) %in% c("positive", "pos", "1") ~ "Positive",
      TRUE ~ as.character(hivstatus)
    ),
    hiv_ring = factor(hiv_ring, levels = c("Negative", "Positive")),
    csec_ring = case_when(
      c_section_new %in% c(1, "1", "yes", "Yes", "YES", "C-section", "C_section", "c-section") ~ "C-section",
      c_section_new %in% c(0, "0", "no", "No", "NO", "Vaginal", "vaginal") ~ "Vaginal",
      TRUE ~ NA_character_
    ),
    csec_ring = factor(csec_ring, levels = c("Vaginal", "C-section"))
  ) %>%
  #select(id, age_ring, hiv_ring, csec_ring, cid, mid)
  select(id, age_ring, hiv_ring, csec_ring)

sm_meta <- map_df %>%
  left_join(meta_df, by = "id") %>%
  transmute(label, id, age_ring, hiv_ring, csec_ring, cid, mid)

## read pairwise nGD distances
dist_df <- read_tsv(
  dist_file,
  col_names = c("sample1", "sample2", "distance"),
  show_col_types = FALSE
)

## identify true mother-infant pairs below threshold
transmission_pairs <- dist_df %>%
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
    map_df %>%
      transmute(
        id,
        true_mother_label = paste0(sm_id, "_bowtie2")
      ),
    by = c("infant_id" = "id")
  ) %>%
  filter(
    mother_label == true_mother_label,
    distance <= transmission_threshold
  )

transmitted_tips <- unique(c(
  transmission_pairs$infant_label,
  transmission_pairs$mother_label
))

tree <- read.tree(tree_file)

anno <- tibble(label = tree$tip.label) %>%
  mutate(
    is_sm = str_detect(label, "^SM-"),
    id_chr = if_else(
      is_sm,
      NA_character_,
      str_remove(label, "_0_bowtie2$")
    ),
    id_num = suppressWarnings(as.integer(id_chr))
  ) %>%
  left_join(
    sm_meta %>%
      select(label, age_ring, hiv_ring, csec_ring, cid, mid) %>%
      rename(
        age_ring_sm = age_ring,
        hiv_ring_sm = hiv_ring,
        csec_ring_sm = csec_ring,
        cid_sm = cid,
        mid_sm = mid
      ),
    by = "label"
  ) %>%
  left_join(
    sm_meta %>%
      select(id, hiv_ring, csec_ring, cid, mid) %>%
      rename(
        id_num = id,
        hiv_ring_id = hiv_ring,
        csec_ring_id = csec_ring,
        cid_id = cid,
        mid_id = mid
      ),
    by = "id_num"
  ) %>%
  mutate(
    age_ring = if_else(is_sm, age_ring_sm, NA_real_),
    hiv_ring = case_when(
      is_sm & hiv_ring_sm == "Positive" ~ "Positive",
      is_sm & hiv_ring_sm == "Negative" ~ "Negative",
      !is_sm & hiv_ring_id == "Positive" ~ "M+",
      !is_sm & hiv_ring_id == "Negative" ~ "M-",
      TRUE ~ NA_character_
    ),
    csec_ring = if_else(is_sm, csec_ring_sm, csec_ring_id),
    cid = if_else(is_sm, cid_sm, cid_id),
    mid = if_else(is_sm, mid_sm, mid_id),
    tip_lab = if_else(is_sm, mid, cid)
  ) %>%
  select(label, age_ring, hiv_ring, csec_ring, cid, mid, tip_lab)

tree_clado <- tree
#tree_clado$edge.length <- rep(1, nrow(tree_clado$edge))
#tree_clado$edge.length <- sqrt(tree$edge.length)

p0 <- ggtree(tree_clado, size = 0.25, layout = "circular")

tip_dat <- p0$data %>%
  filter(isTip) %>%
  left_join(anno, by = "label") %>%
  mutate(
    sample_type = if_else(grepl("^SM-", label), "Mother", "Infant")
  )

p <- p0+
  geom_tiplab(
    data = tip_dat,
    aes(label = tip_lab),
    size = 2,
    color = "grey30",
    offset = 0.01
  ) +
  geom_tippoint(
    data = tip_dat,
    aes(color = sample_type),
    size = 1.0
  ) +
  scale_color_manual(
    values = c("Mother" = "red", "Infant" = "gray60")
  ) +
  #geom_hilight(node = 193, fill = "purple", alpha = 0.5) +
  #geom_hilight(node = 202, fill = "purple", alpha = 0.5) +
  geom_tippoint(
    data = tip_dat %>% filter(label %in% transmitted_tips),
    aes(x = x, y = y),
    inherit.aes = FALSE,
    color = "purple",
    size = 3
  ) +
  theme_void()

ggsave(filename = "./strain/treeshrink/treeshrink_17256.png", plot = p, width = 12, height = 12, dpi = 300)


