rm(list=ls())
getwd()
setwd("/Users/wm897/Dropbox (Partners HealthCare)/MGH/AC/AC/Lisa Bebell/")
library(maaslin3)
library(dplyr)
library(tidyverse)

all <- read.csv(file="./mgx/stool/data/Uganda_all_168.csv",check.names = FALSE)
rownames(all) <- all$id

metadata_hiv <- as.data.frame(all[,colnames(all) %in% c("hivstatus","total.reads")])
metadata_hiv$hivstatus <-
  factor(metadata_hiv$hivstatus, levels = c('Negative', 'Positive'))
  


path <- all[,401:591]



######1) maaslin3 for hiv-pathway####

maaslin3_function <- function(metadata,name) {
  maaslin3(input_data       = path,
           input_metadata   = metadata,
           output           = paste('./mgx/stool/results/maaslin3/path/', '/', name,sep=''),
           normalization = 'TSS',
           transform = 'LOG',
           augment = TRUE,
           standardize = TRUE,
           max_significance = 0.25,
           median_comparison_abundance = TRUE,
           median_comparison_prevalence = FALSE,
           max_pngs = 100,
           cores = 1,
           save_models = TRUE)
}
maaslin3_function(metadata_hiv,'hiv')


######2) maaslin3 for hiv-slope-pathway####
metadata_hiv_slope <- as.data.frame(all[,colnames(all) %in% c("hivstatus","total.reads","Slope_length")])
metadata_hiv_slope$hivstatus <-
  factor(metadata_hiv_slope$hivstatus, levels = c('Negative', 'Positive'))

maaslin3_function(metadata_hiv_slope,'hiv_slope')


######3) heatmap for both HIV and slope results####
# Read in data
all_results <- read.csv(file = "./mgx/stool/results/maaslin3/path/hiv_slope/all_results.tsv",
                        header = TRUE, sep = "\t")

# Filter for significant p-values and remove "total.reads"
significant_features <- subset(all_results, qval_individual < 0.25 & metadata != "total.reads")

# Get unique features
sigfeatures <- unique(significant_features[, "feature", drop = FALSE])

# Keep results only for those significant features
sig_results <- all_results[all_results$feature %in% sigfeatures$feature, ]

# remove total_reads
sig_results <- sig_results[sig_results$metadata != "total.reads", ]

# remove NA
sig_results <- sig_results[sig_results$metadata != "total.reads", ]

write.csv(sig_results, file = "./mgx/stool/results/maaslin3/path/sig_results.csv")


sig_results$feature <- sig_results$feature |>
  gsub("\\.\\.", " ", x = _) |>              # ".." → ": "
  gsub("\\.", " ", x = _) |>                  # "." → " "
  gsub(" +", " ", x = _) |>                   # remove trailing white space
  gsub("[[:space:]]+$", "", x = _)            # Trim trailing spaces


# Filter and rank features
hiv_prevalence_ranked <- sig_results %>%
  filter(metadata == "hivstatus", model == "prevalence") %>%
  arrange(coef)  # use `asc()` for increasing order

rank <- hiv_prevalence_ranked$feature

sig_results <- sig_results %>%
  mutate(
    feature = factor(feature, levels = rank),
    model = factor(model, levels = c("abundance","prevalence")),  # adjust as needed
    metadata = factor(metadata, levels = c("hivstatus","Slope_length"))
  )

sig_results$qval_cat <- cut(
  sig_results$qval_individual,
  breaks = c(-Inf, 0.05, 0.1, 0.25, Inf),
  labels = c("< 0.05", "0.05-0.1", "0.1-0.25", "> 0.25")
)


dodge <- position_dodge(width = 0.5)

vir_cols <- viridis(3, option = "D", direction = -1)


p_heatmap <- ggplot(sig_results %>% filter(!is.na(qval_cat)),
aes(x = coef, y = feature, color = qval_cat, shape = model, group = model)) +
  geom_point(position = dodge, size = 4) +
  geom_errorbar(
    aes(xmin = coef - stderr, xmax = coef + stderr),
    width = 0.2,
    position = dodge
  ) +
  # geom_text(
  #   data = sig_results %>% filter(qval_individual < 0.25),
  #   aes(label = "*"),
  #   size = 8,
  #   color = "black",
  #   hjust = 0,
  #   position = dodge,
  # ) +
  facet_wrap(~ metadata, labeller = labeller(
    metadata = c(
      hivstatus = "HIV status",
      Slope_length = "Slope"
    )
  )) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  theme_classic(base_size = 16) +
  scale_color_manual(
    name = "FDR-adjusted p value",
    values = c(
      "< 0.05"   = vir_cols[1],
      "0.05-0.1" = vir_cols[2],
      "0.1-0.25" = vir_cols[3],
      "> 0.25"   = "grey60"
    )
  )+
  scale_shape_manual(values = c(16, 17)) +
  guides(shape = guide_legend(title = "Model")) +
  theme(
    axis.line = element_line(colour = 'black', size = 0.5),
    strip.text = element_text(face = "bold"),
    strip.background = element_blank(),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text( size = 18),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.title = element_text(size = 16, face = "bold"),
    legend.position = 'bottom',
    legend.direction = 'vertical',
    legend.box = 'horizontal'
  ) +
  labs(
    #title = "Model Coefficients for HIV and Growth Variables",
    x = "Coefficient (± SE)",
    y = "Feature"
  )

print(p_heatmap)

ggsave(filename = "./mgx/stool/results/maaslin3/path/heatmap.png", plot = p_heatmap, width = 16, height = 12, dpi = 300)

summary(sig_results)

######5) bug contribution to the pathways####
path1 <- read.csv(file="./mgx/stool/data/pathabundance_relab.tsv", header=TRUE, sep="\t")
path1$X..Pathway <- make.names(path1$X..Pathway)


path_sig_results <- read.csv("./mgx/stool/results/maaslin3/path/sig_results.csv")

# Get unique features
sigfeatures <- unique(path_sig_results[, "feature", drop = FALSE])

# Combine all features into one regex pattern
pattern <- paste(sigfeatures$feature, collapse = "|")

# Filter rows with partial matches
path2 <- path1[grepl(pattern, path1$X..Pathway), ] #218

# reshape to long format
df_long <- path2 %>%
  pivot_longer(
    cols = -X..Pathway,
    names_to = "ID",
    values_to = "Abundance"
  )

# Split pathway and bug name
df_long <- df_long %>%
  mutate(
    Source = case_when(
      grepl("unclassified", X..Pathway, ignore.case = TRUE) ~ "Unclassified",
      grepl("g__", X..Pathway) ~ sub(".*(g__.*)", "\\1", X..Pathway),
      TRUE ~ "Total"
    ),
    BasePathway = case_when(
      Source == "Unclassified" ~ sub("\\.unclassified.*", "", X..Pathway, ignore.case = TRUE),
      Source == "Total" ~ X..Pathway,
      TRUE ~ sub("\\.g__.*", "", X..Pathway)
    )
  )

# Get totals
totals <- df_long %>%
  dplyr::filter(Source == "Total") %>%
  dplyr::select(BasePathway, ID, Total = Abundance) #4704 28*168

# Join bug-level data with totals (will match by BasePathway and ID)
df_bugs <- df_long %>%
  filter(Source != "Total") %>%
  left_join(totals, by = c("BasePathway", "ID")) #31920

# Add back pathways that have only Total (no bug-level data)
totals_only <- totals %>%
  anti_join(df_bugs, by = c("BasePathway", "ID")) %>%
  mutate(
    Source = "TotalOnly",
    Abundance = NA_real_,
    X..Pathway = BasePathway
  ) #168

df_bugs <- bind_rows(df_bugs, totals_only) #32088


# Compute backup total by summing bugs (for imputation if needed)
computed_totals <- df_bugs %>%
  group_by(BasePathway, ID) %>%
  summarise(SumBugs = sum(Abundance, na.rm = TRUE), .groups = "drop") #4704

# Merge and create a clean total and safe Percent
df_bugs <- df_bugs %>%
  left_join(computed_totals, by = c("BasePathway", "ID")) %>%
  mutate(
    FinalTotal = case_when(
      is.na(Total) ~ SumBugs,       # Use bug sum if Total is NA
      Total == 0 ~ NA_real_,        # Avoid divide-by-zero
      TRUE ~ Total
    ),
    Percent = case_when(
      Source == "TotalOnly" ~ 0,
      !is.na(FinalTotal) & FinalTotal > 0 ~ (Abundance / FinalTotal) * 100,
      TRUE ~ NA_real_                     # Set percent to NA when total is 0 or NA
    )
  ) #32088

# filter out totals=NA
df_bugs <- df_bugs %>%
  filter(!is.na(Percent)) #19508


# genus
df_bugs <- df_bugs %>%
  mutate(
    Genus = ifelse(
      grepl("g__", Source),
      sub("^(g__[^\\.]+).*", "\\1", Source),  # Extract genus
      Source  # Keep "Other" and "Unclassified" as-is
    )
  )

# species
df_bugs <- df_bugs %>%
  mutate(
    Species = ifelse(
      grepl("s__", Source),
      sub(".*s__", "", Source),
      Source  # keep 'Unclassified' or 'Other' as-is
    )
  )

# Calculate mean contribution per bug and pathway
mean_contrib <- df_bugs %>%
  group_by(BasePathway, Species, Genus) %>%
  summarise(MeanPercent = mean(Percent, na.rm = TRUE), .groups = "drop") #191

# Get top 3 bugs per pathway
top_bugs <- mean_contrib %>%
  group_by(BasePathway) %>%
  slice_max(order_by = MeanPercent, n = 3, with_ties = FALSE) %>%
  ungroup() #74

# Calculate total percent per pathway and ID (excluding TotalOnly)
percent_remainder <- top_bugs %>%
  group_by(BasePathway) %>%
  summarise(Remaining = 100 - sum(MeanPercent, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    Genus = "Other",
    Species = "Other",
    MeanPercent = Remaining
  )

percent_remainder <- percent_remainder %>%
  dplyr::select(-Remaining)

# Bind it to df_bugs
top_bugs <- bind_rows(top_bugs, percent_remainder) #102


path_sig_results$feature <- path_sig_results$feature |>
  gsub("\\.\\.", " ", x = _) |>              # ".." → ": "
  gsub("\\.", " ", x = _) |>                  # "." → " "
  gsub(" +", " ", x = _) |>                   # remove trailing white space
  gsub("[[:space:]]+$", "", x = _)            # Trim trailing spaces

# Filter and rank features
hiv_prevalence_ranked <- path_sig_results %>%
  filter(metadata == "hivstatus", model == "prevalence") %>%
  arrange(coef)  # use `asc()` for increasing order

rank <- hiv_prevalence_ranked$feature


top_bugs$BasePathway <- top_bugs$BasePathway |>
  gsub("\\.\\.", " ", x = _) |>              # ".." → ": "
  gsub("\\.", " ", x = _) |>                  # "." → " "
  gsub(" +", " ", x = _) |>                   # remove trailing white space
  gsub("[[:space:]]+$", "", x = _)            # Trim trailing spaces

top_bugs <- top_bugs %>%
  mutate(BasePathway = factor(BasePathway, levels = rank))

library(colorspace)
genus_list <- unique(top_bugs$Genus)
genus_base_colors <- setNames(qualitative_hcl(length(genus_list), palette = "Dark 3"), genus_list)

# Create smooth shades per bug within each genus
# Generate similar shades per bug within each genus
bug_colors <- top_bugs %>%
  distinct(Species, Genus) %>%
  group_by(Genus) %>%
  mutate(
    bug_index = row_number(),
    n_bugs = n()
  ) %>%
  rowwise() %>%
  mutate(
    BugColor = lighten(genus_base_colors[Genus], amount = seq(0.1, 0.5, length.out = n_bugs)[bug_index])
  ) %>%
  ungroup() %>%
  dplyr::select(Species, BugColor) %>%
  tibble::deframe()

# Override color for "Unclassified"
bug_colors["Unclassified"] <- "gray"
bug_colors["Other"] <- "Seashell"

top_bugs <- top_bugs %>%
  mutate(Species = ifelse(Species == "TotalOnly", "Unclassified", Species))

top_bugs$Species <- factor(top_bugs$Species, levels = rev(levels(factor(top_bugs$Species))))

p_barplot <- ggplot(top_bugs, aes(y = BasePathway, x = MeanPercent, fill = Species)) +
  geom_col(position = "stack", width=0.7) +
  scale_fill_manual(values = bug_colors) +
  labs(
    #title = "Mean % Contribution of Top Bugs to Pathways",
    y = "Pathway",
    x = "Mean % Contribution"
  ) +
  theme_classic(base_size = 16)+
  theme(
    axis.line.x = element_line(colour = 'black', size = 0.5),
    axis.line.y = element_blank(),
    axis.text.x = element_text(size = 14, color = "black"),
    axis.text.y = element_blank(),
    axis.title.x = element_text( size = 18),
    axis.title.y = element_blank(),
    strip.background = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.title = element_text(size = 16, face = "bold"),
    legend.position = 'right',
    legend.direction = 'vertical',
    legend.box = 'vertical'
  )+ 
  guides(fill = guide_legend(ncol = 1))  # More compact legend layout
  
print(p_barplot)
ggsave(filename = "./mgx/stool/results/maaslin3/path/bug_contribution.png", plot = p_barplot, width = 8, height = 8, dpi = 300)

# combine heatmap + contribution figure 
library(patchwork)
p_combine <- p_heatmap + p_barplot +
  plot_layout(widths = c(5, 1)) &
  theme(plot.margin = ggplot2::margin())
ggsave(filename = "./mgx/stool/results/maaslin3/path/combine_new.png", plot = p_combine, width = 24, height = 12, dpi = 300)


