# pcoa biplot of infant species (Fig 1B)
# last update date: 6/7/2026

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


library(vegan)
library(ggplot2)
library(gridExtra)
library(ggrepel)

species_all <- read.csv('./mgx/stool/data/Uganda_species_filtered.csv')
rownames(species_all) <- species_all$id
species_all <- species_all[,-1]

bugs_pcoa <- species_all

#samples in rows
bugs_pcoa <- capscale(bugs_pcoa ~ 1, distance = 'bray') 
## variance explained
eig <- eigenvals(bugs_pcoa)
variance.bugs <- eig / sum(eig[eig > 0])
x_variance.bugs <- as.integer(variance.bugs[1]*100)
y_variance.bugs <- as.integer(variance.bugs[2]*100)

# sample scores
ord.scores <- as.data.frame(scores(bugs_pcoa, display = "sites"))

## fit taxa vectors
bug_fit <- envfit(bugs_pcoa, species_all, permutations = 999)

bug_vec <- as.data.frame(scores(bug_fit, display = "vectors"))
bug_vec$taxon <- rownames(bug_vec)
bug_vec$r2 <- bug_fit$vectors$r
bug_vec$pval <- bug_fit$vectors$pvals

## keep strongest taxa
  bug_vec_top <- bug_vec %>%
  filter(pval < 0.01, r2 > 0.2) %>%
  arrange(pval, desc(r2))

## scale arrows
  arrow_multiplier <- 0.75
  label_multiplier <- 1.6
  
  bug_vec_top$MDS1_arrow <- bug_vec_top$MDS1 * arrow_multiplier
  bug_vec_top$MDS2_arrow <- bug_vec_top$MDS2 * arrow_multiplier
  
  bug_vec_top$label_x <- bug_vec_top$MDS1 * label_multiplier
  bug_vec_top$label_y <- bug_vec_top$MDS2 * label_multiplier

## sample scores
ord.scores <- as.data.frame(scores(bugs_pcoa, display = "sites"))
ord.scores$id <- rownames(ord.scores)

metadata <- read.csv("./mgx/stool/data/Uganda_metadata_168.csv")
ord.scores.meta <- merge(metadata, ord.scores, by = "id")

hiv_colors <- c("#0072B2", "#D55E00")

plot <- ggplot(ord.scores.meta, aes(x = MDS1, y = MDS2, fill = hivstatus)) +
  geom_point(
    size = 5,
    alpha = 0.9,
    color = "black",
    shape = 21,
    stroke = 1.2
  ) +
  geom_segment(
    data = bug_vec_top,
    aes(
      x = 0,
      y = 0,
      xend = MDS1_arrow,
      yend = MDS2_arrow
    ),
    inherit.aes = FALSE,
    arrow = arrow(length = unit(0.25, "cm")),
    color = "black",
    linewidth = 0.7
  ) +
  geom_text_repel(
    data = bug_vec_top,
    aes(
      x = label_x,
      y = label_y,
      label = taxon
    ),
    inherit.aes = FALSE,
    size = 4,
    max.overlaps = Inf,
    box.padding = 0.6,
    point.padding = 0.6,
    segment.color = "grey50"
  ) +
  ## Use same palette for color and fill
  scale_color_manual(values=hiv_colors, name = "HIV status") +
  scale_fill_manual(values=hiv_colors,  name = "HIV Status") +
  theme_nature() +
  theme(
    legend.position = "right",
    legend.direction = "vertical",
    legend.box = "horizontal"
  ) +
  xlab(paste0("PCoA1 (", format(x_variance.bugs, digits = 2, nsmall = 1), "%)")) +
  ylab(paste0("PCoA2 (", format(y_variance.bugs, digits = 2, nsmall = 1), "%)")) +
  coord_fixed(ratio = 0.8,clip = "off")

ggsave(
  "./mgx/stool/results/pcoa/pcoa_hiv_biplot.jpg",
  plot = plot,
  width = 9,
  height = 7,
  dpi = 300
)