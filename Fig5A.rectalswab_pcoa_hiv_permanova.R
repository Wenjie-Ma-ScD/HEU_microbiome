# Purpose: maternal microbiome by HIV (PCoA, PERMANOVA)
# by: Wenjie Ma
# Last update date: 6/11/26


rm(list=ls())
getwd()
setwd("/Users/wm897/Dropbox (Partners HealthCare)/MGH/AC/AC/Lisa Bebell/")

library(vegan)
library(ggplot2)
library(dplyr)
library(permabrioche)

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

theme_set(theme_nature())
hiv_colors <- c("#0072B2", "#D55E00")



## Maternal rectal swab species PCoA + PERMANOVA ####

## Read species table ####

rsdata <- read.csv(
  "./mgx/full_rectal_swab/data/Uganda_rectal_swab_species_filtered_nonSGB_168.csv",
  check.names = FALSE
)

rownames(rsdata) <- rsdata$id
rsdata <- rsdata[, -1]


## Read metadata ####


metadata <- read.csv(
  "./mgx/stool/data/Uganda_all_168.csv",
  check.names = FALSE
)

rownames(metadata) <- metadata$id


## Keep common samples ####

common_ids <- intersect(rownames(rsdata), rownames(metadata))

rsdata <- rsdata[common_ids, , drop = FALSE]
metadata <- metadata[common_ids, , drop = FALSE]

metadata$hivstatus <- factor(
  metadata$hivstatus,
  levels = c("Negative", "Positive")
)

## Bray-Curtis distance ####


dist_mat <- vegdist(rsdata, method = "bray")


## PCoA ####


pcoa <- capscale(rsdata ~ 1, distance = "bray")

eig <- eigenvals(pcoa)
variance <- eig / sum(eig[eig > 0])

x_variance <- round(variance[1] * 100, 1)
y_variance <- round(variance[2] * 100, 1)

ord_scores <- as.data.frame(scores(pcoa, display = "sites"))
ord_scores$id <- rownames(ord_scores)

ord_scores_meta <- ord_scores %>%
  left_join(
    metadata %>% mutate(id = rownames(metadata)),
    by = "id"
  )


## Plot PCoA by HIV ####


hiv_colors <- c(
  "Negative" = "#0072B2",
  "Positive" = "#D55E00"
)

plot_hiv <- ggplot(
  ord_scores_meta,
  aes(x = MDS1, y = MDS2, fill = hivstatus)
) +
  geom_point(
    size = 5,
    alpha = 0.9,
    color = "black",
    shape = 21,
    stroke = 1.2
  ) +
  scale_fill_manual(
    values = hiv_colors,
    name = "HIV status"
  ) +
  theme_nature() +
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16, face = "bold"),
    legend.position = "right",
    legend.direction = "vertical",
    legend.box = "horizontal",
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5)
  ) +
  xlab(paste0("PCoA1 (", x_variance, "%)")) +
  ylab(paste0("PCoA2 (", y_variance, "%)")) +
  coord_fixed(ratio = 1)

print(plot_hiv)

ggsave(
  "./mgx/full_rectal_swab/results/pcoa_hiv.jpg",
  plot = plot_hiv,
  width = 7,
  height = 6,
  dpi = 300
)


## ----------------------------
## PERMANOVA using adonis2 ####
## ----------------------------

set.seed(123)

adonis_hiv <- adonis2(
  dist_mat ~ hivstatus,
  data = metadata,
  permutations = 999
)

#R2=R2adonis - (g-1)/(N-1)

# extract PERMANOVA R²
R2_adonis <- adonis_hiv$R2[1]

# null-centered R²
N <- nrow(metadata)
g <- nlevels(factor(metadata$hivstatus))

R2_nullcenter <- R2_adonis - (g - 1)/(N - 1)

adonis_df <- as.data.frame(adonis_hiv)

adonis_df$R2_nullcenter <- NA
adonis_df$R2_nullcenter[1] <- R2_nullcenter

write.csv(
  adonis_df,
  "./mgx/full_rectal_swab/results/permanova_adonis_hiv.csv"
)
