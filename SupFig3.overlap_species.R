rm(list=ls())
getwd()
setwd("/Users/wm897/Dropbox (Partners HealthCare)/MGH/AC/AC/Lisa Bebell/")

#### species shared across mom-infant pairs ####
rsdata <- read.csv(file="./mgx/full_rectal_swab/data/Uganda_rectal_swab_species_filtered_nonSGB_168.csv") #168 samples

taxa <- read.csv(file="./mgx/stool/data/Uganda_species_filtered.csv") #168

#common ids
common_ids <- intersect(rsdata$id, taxa$id) #164 common ids

#subset both data by common ids
rsdata_common <- rsdata[rsdata$id %in% common_ids, ]
taxa_common <- taxa[taxa$id %in% common_ids, ]

#identify overlapping columns
shared_cols <- intersect(names(rsdata_common), names(taxa_common)) #50 species

missing_cols <- setdiff(names(taxa_common), shared_cols)

rsdata_common <- rsdata_common[, c(shared_cols)]
taxa_common <-  taxa_common[, c(shared_cols)]


# Align rows by ID
rsdata_common_sorted <- rsdata_common[order(rsdata_common$id), ]
taxa_common_sorted <- taxa_common[order(taxa_common$id), ]


shared_species_list <- lapply(unique(rsdata_common_sorted$id), function(pid) {
  # Subset rows by pair_id
  mom_row <- rsdata_common_sorted[rsdata_common_sorted$id == pid, ]
  infant_row <- taxa_common_sorted[taxa_common_sorted$id == pid, ]
  
  # Select only species columns (adjust if needed)
  mom_species <- mom_row[ , !(names(mom_row) %in% "id")]
  infant_species <- infant_row[ , !(names(infant_row) %in% "id")]
  
  # Identify species present in both (non-zero or TRUE in both)
  shared <- names(mom_species)[
    as.logical(mom_species) & as.logical(infant_species)
  ]
  
  # Return named list entry
  list(id = pid, shared_species = shared)
})

# Convert to a more useful data frame if needed
shared_df <- do.call(rbind, lapply(shared_species_list, function(x) {
  if (length(x$shared_species) == 0) {
    # No shared species: return NA
    data.frame(id = x$id, species = NA_character_)
  } else {
    # One or more shared species
    data.frame(id = x$id, species = x$shared_species)
  }
}))

library(ggplot2)
library(dplyr)

# Count shared species per pair (excluding NAs)
shared_counts <- shared_df %>%
  filter(!is.na(species)) %>%
  count(id, name = "num_shared_species")

# Plot
ggplot(shared_counts, aes(x = id, y = num_shared_species)) +
  geom_col() +
  labs(title = "Shared Microbial Species per Mom-Infant Pair",
       x = "Pair ID",
       y = "Number of Shared Species") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

species_counts <- shared_df %>%
  filter(!is.na(species)) %>%
  count(species, name = "num_pairs") %>%
  arrange(desc(num_pairs))

write.csv(species_counts,file = "./strain/analysis/shared species/species_counts.csv")


species_counts_ge10 <- species_counts %>%
  #slice_max(order_by = num_pairs, n = 20)
  filter(num_pairs >= 10)

# Plot top 20 shared species
plot <- species_counts_20 %>%
  ggplot(aes(x = reorder(species, num_pairs), y = num_pairs)) +
  geom_col(fill="steelblue",width=0.7) +
  coord_flip() +
  labs(title = "Most Common Shared Species Across Mom-Infant Pairs",
       x = "Species",
       y = "Number of Pairs Sharing") +
  theme_classic(base_size = 16) +
  theme(
    axis.line = element_line(colour = 'black', size = 0.5),
    plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
    axis.title.x = element_text(size = 16, margin = margin(t = 12),face = "bold"),
    axis.title.y = element_text(size = 16, margin = margin(r = 12),face = "bold"),
    axis.text = element_text(size = 14, color = "black"),
    panel.grid.major.y = element_blank(),   # cleaner look
    panel.grid.minor = element_blank()
  )
print(plot)
ggsave(filename='./strain/analysis/shared species/shared_species.jpg', plot=plot, width = 8, height = 6, dpi = 300)

#### correlations for each species between moms and infants ####
# Compute correlation for each species between mom-infant (how well do moms and infants correlate for this species across pairs)

mom_data <- rsdata_common_sorted
rownames(mom_data) <- mom_data$id
mom_data <- mom_data[,!colnames(mom_data) %in% c("id")]

infant_data <- taxa_common_sorted
rownames(infant_data) <- infant_data$id
infant_data <- infant_data[,!colnames(infant_data) %in% c("id")]

# species_cor <- mapply(function(mom, infant) cor(mom, infant, method = "spearman"),
#                       mom_data, infant_data)
# # Look at the distribution
# species_cor

# use ma2_df
library(tidyverse)
cor_results <- map2_df(mom_data, infant_data, ~{
  test <- cor.test(.x, .y, method = "spearman")
  data.frame(cor = test$estimate, p = test$p.value)
})

# Add species names
rownames(cor_results) <- colnames(mom_data)
cor_results$species <- rownames(cor_results)

# attach correlation with overlapping species results
rownames(species_counts) <- species_counts$species

all <- left_join(species_counts_ge10,cor_results,by="species")
all <- all %>%
  mutate(sig_label = ifelse(p < 0.05, "*", ""))

# Plot shared species
plot <- all %>%
  ggplot(aes(y = reorder(species, num_pairs), x = num_pairs, fill = cor)) +
  geom_col(width=0.7,color="black") +
  #geom_text(aes(label = sig_label), size = 8, hjust = 0.1, vjust=0.2)+
  geom_text(
    data = all,
    aes(
      x = num_pairs,
      y = as.numeric(reorder(species, num_pairs)) - 0.25,  # nudge down
      label = sig_label
    ),
    inherit.aes = FALSE,
    size = 8,
    hjust = -0.1,   # a bit to the right of each bar
    vjust = 0.5
  ) +
  #coord_flip() +
  scale_fill_gradient2(
    low = "#2166AC",      # RdBu blue
    mid = "#F7F7F7",      # RdBu white
    high = "#B2182B",     # RdBu red
    limits = c(-0.4, 0.4),   # optional: set range of correlations -0.14 to 0.32
    name = "Spearman r"
  ) +
  labs(title = "Most Commonly Shared Species Across Mom-Infant Pairs",
       x = "Number of Pairs Sharing",
       y = "Species") +
  theme_classic(base_size = 16) +
  theme(
    axis.line = element_line(colour = 'black', size = 0.5),
    plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
    axis.title.x = element_text(size = 16, margin = margin(t = 12),face = "bold"),
    axis.title.y = element_text(size = 16, margin = margin(r = 12),face = "bold"),
    axis.text = element_text(size = 14, color = "black"),
    #axis.text.x = element_text(angle = 60, hjust = 1),  # rotate x-axis labels
    panel.grid.major.y = element_blank(),   # cleaner look
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.justification = "left",
    legend.key.height = unit(0.3, "cm"),
    legend.key.width  = unit(1.5, "cm"),
    legend.text = element_text(size = 12),
    plot.margin = margin(t = 20, r = 20, b = 40, l = -20)
  )
print(plot)
ggsave(filename='./strain/analysis/shared species/shared_species.jpg', plot=plot, width = 8, height = 8, dpi = 300)


# 