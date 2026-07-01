# Maternal HIV serostatus, infant gut microbiome and growth (Fig 2)
# Last update date: 6/9/2026

rm(list=ls())
getwd()
setwd("/Users/wm897/Dropbox (Partners HealthCare)/MGH/AC/AC/Lisa Bebell/")
library(maaslin3)

all <- read.csv(file="./mgx/stool/data/Uganda_all_168.csv")
rownames(all) <- all$id

metadata_hiv <- as.data.frame(all[,colnames(all) %in% c("hivstatus","total.reads")])
metadata_hiv$hivstatus <-
  factor(metadata_hiv$hivstatus, levels = c('Negative', 'Positive'))
  
species <- all[,2:99]

all$length_change_3_24 <- all$childlength_24m-all$childlength_3m


######1) maaslin3 for hiv-species####

maaslin3_function <- function(metadata,name) {
  maaslin3(input_data       = species,
           input_metadata   = metadata,
           output           = paste('./mgx/stool/results/maaslin3/species/', '/', name,sep=''),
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


maaslin_plot_results_from_output(
  output           = './mgx/stool/results/maaslin3/species/hiv/',
  normalization = "TSS",
  transform = "LOG",
  max_significance = 0.25,
  median_comparison_abundance = TRUE,
  median_comparison_prevalence = FALSE,
  metadata_hiv,
  max_pngs=50,
  summary_plot_first_n=50,
  coef_plot_vars = "hivstatus Positive",
  heatmap_vars = "hivstatus Positive")


######2a) maaslin3 for hiv-slope-species####
metadata_hiv_slope <- as.data.frame(all[,colnames(all) %in% c("hivstatus","total.reads","Slope_length")])
metadata_hiv_slope$hivstatus <-
  factor(metadata_hiv_slope$hivstatus, levels = c('Negative', 'Positive'))

maaslin3_function(metadata_hiv_slope,'hiv_slope')

######2b) maaslin3 for hiv-length_3m-species####
metadata_hiv_length3m <- as.data.frame(all[,colnames(all) %in% c("hivstatus","total.reads","childlength_3m")])
metadata_hiv_length3m$hivstatus <-
  factor(metadata_hiv_length3m$hivstatus, levels = c('Negative', 'Positive'))
maaslin3_function(metadata_hiv_length3m,'hiv_length3m')

######2c) maaslin3 for hiv-change-species####
metadata_hiv_change <- as.data.frame(all[,colnames(all) %in% c("hivstatus","total.reads","length_change_3_24")])
metadata_hiv_change$hivstatus <-
  factor(metadata_hiv_change$hivstatus, levels = c('Negative', 'Positive'))
maaslin3_function(metadata_hiv_change,'hiv_change_3_24')

######2d) maaslin3 for hiv-slope-species (more covariates)####
metadata_hiv_slope_mv <- as.data.frame(all[,colnames(all) %in% c("hivstatus","total.reads","Slope_length","age_final","c_section_new","neonate_admit","childabx_3m_new","matbf_3m")])
metadata_hiv_slope_mv$hivstatus <-
  factor(metadata_hiv_slope_mv$hivstatus, levels = c('Negative', 'Positive'))
maaslin3_function(metadata_hiv_slope_mv,'hiv_slope_mv')

######2e) maaslin3 for hiv-slope-species (more covariates)####
metadata_hiv_slope_test <- as.data.frame(all[,colnames(all) %in% c("hivstatus","total.reads","Slope_length","neonate_admit","childabx_3m_new")])
metadata_hiv_slope_test$hivstatus <-
  factor(metadata_hiv_slope_test$hivstatus, levels = c('Negative', 'Positive'))
maaslin3_function(metadata_hiv_slope_test,'hiv_slope_test')

######2f) maaslin3 for hiv-weight slope-species####
metadata_hiv_wtslope <- as.data.frame(all[,colnames(all) %in% c("hivstatus","total.reads","Slope_wt")])
metadata_hiv_wtslope$hivstatus <-
  factor(metadata_hiv_wtslope$hivstatus, levels = c('Negative', 'Positive'))

maaslin3_function(metadata_hiv_wtslope,'hiv_wtslope')


######3) HIV-associations: barplot for prevalence + density plot for abundances####
# Enterococcus_faecium
# Actinomyces_urogenitalis

library(ggplot2)
library(dplyr)
library(patchwork)
library(viridis)

plot_prevalence_density <- function(taxa_col,output_dir = ".", dpi = 300, width = 4, height = 6){
  data <- all
  # Create binary variable for prevalence
  data$prevalence <- ifelse(data[[taxa_col]] > 0, 1, 0)
  
  prevalence_by_group <- data %>%
    group_by(hivstatus) %>%
    summarise(prevalence = mean(prevalence) * 100)  # Convert to percentage
  
  cols <- c("Negative" = "#0072B2",
            "Positive" = "#D55E00")
  
  #prevalence plot
  plot1 <- ggplot(prevalence_by_group, aes(x = hivstatus, y = prevalence, fill = hivstatus)) +
    geom_col(show.legend = FALSE,width=0.6) +
    geom_text(aes(label = sprintf("%.1f%%", prevalence)), vjust = -0.5, size=4) +
    labs(title = taxa_col,
         y = "Prevalence (%)", x = "HIV") +
    ylim(0, 100) +
    theme_classic(base_size=16) +
    #scale_fill_brewer(palette = "Set2", name = "HIV status")+
    scale_fill_manual(values = cols)+
    theme(
      axis.line = element_line(colour = 'black', size=0.5),
      axis.text = element_text(size = 14, color = "black"),
      axis.title = element_text( size = 16),
      legend.text = element_text(size=14), 
      legend.title = element_text(size=16,face="bold"),
      legend.position = 'right', legend.direction = 'vertical', legend.box = 'horizontal',
      plot.title = element_text( size = 16,face="bold", hjust=0.5))
  print(plot1)
  # Save to JPEG
  output_file <- file.path(output_dir, paste0(taxa_col, "_combined.jpeg"))
  ggsave(output_file, plot = plot1, width = width, height = height, dpi = dpi)
  
  return(plot1)
}

# Apply to multiple taxa
taxa_list <- c("Enterococcus_faecium", "Actinomyces_urogenitalis","Corynebacterium_aurimucosum","Corynebacterium_xerosis",
               "Veillonella_seminalis","Bifidobacterium_longum")

# Directory to save the plots
output_dir <- "./mgx/stool/results/maaslin3/species/prevalence_density"
if (!dir.exists(output_dir)) dir.create(output_dir)

# Loop through and apply the function
for (taxa in taxa_list) {
  plot_prevalence_density(taxa_col = taxa, output_dir = output_dir)
}

######4) slope-associations: scatter plots for abundances####
# Dolosigranulum_pigrum
# Streptococcus_pneumoniae
# Enterococcus_faecium

# Filter out zero values
data <- all

plot_taxa_vs_slope <- function(taxa_col,output_dir = ".", dpi = 300, width = 6, height = 6){
data_filtered <- data %>%
  filter(.data[[taxa_col]] > 0) %>%
  mutate(value = log2(.data[[taxa_col]]))
# Scatter plot
plot <- ggplot(data_filtered, aes(x = value, y = Slope_length)) +
  geom_point(size = 5, alpha=0.9) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE,size=2)+
  labs(x="Log2(relative abundance)",y = "Infant growth rate",title = taxa_col) +
  theme_classic(base_size=16) +
  scale_fill_viridis_d(option="E",direction = 1)+
  scale_color_viridis_d(option = "E", direction = 1) +  # Add to match fill
  theme(
    axis.line = element_line(colour = 'black', size=0.5),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text( size = 16),
    legend.text = element_text(size=14), 
    legend.title = element_text(size=16,face="bold"),
    legend.position = 'right', legend.direction = 'vertical', legend.box = 'horizontal',
    plot.title = element_text(size = 16,face="bold", hjust=0.5))
print(plot)
# Save to JPEG
output_file <- file.path(output_dir, paste0(taxa_col, ".jpeg"))
ggsave(output_file, plot = plot, width = width, height = height, dpi = dpi)
return(plot)
}

# Apply to multiple taxa
taxa_list <- c("Dolosigranulum_pigrum", "Streptococcus_pneumoniae","Enterococcus_faecium","Bifidobacterium_longum")

# Directory to save the plots
output_dir <- "./mgx/stool/results/maaslin3/species/scatter"
if (!dir.exists(output_dir)) dir.create(output_dir)

# Loop through and apply the function
for (taxa in taxa_list) {
  plot_taxa_vs_slope(taxa_col = taxa, output_dir = output_dir)
}

######5) slope-associations: boxplots for prevalences####
# Function to generate boxplot based on presence/absence of a given bug
plot_slope_vs_bug_presence <- function(data, taxa_col, output_dir = "./mgx/stool/results/maaslin3/species/species_slope", width = 4, height = 6, dpi = 300) {
  
  # Create binary column for presence/absence
  data <- data %>%
    mutate(presence = ifelse(.data[[taxa_col]] > 0, "Present", "Absent"),
           presence = factor(presence, levels = c("Absent", "Present")))
  
  # Boxplot
  p <- ggplot(data, aes(x = presence, y = Slope_length, fill = presence)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
    geom_jitter(aes(fill = presence), width = 0.05, alpha = 0.5, size = 3, color = "black", shape=21) +
    scale_fill_manual(values = c("Absent" = "#B4464B", "Present" = "#4682B4")) +
    #scale_color_manual(values = c("Absent" = "#B4464B", "Present" = "#4682B4")) +
    labs(
      title = taxa_col,
      #x = "Taxa Presence",
      y = "Infant growth rate"
    ) +
    theme_classic(base_size = 16) +
    theme(
      axis.line = element_line(colour = 'black', size=0.5),
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      axis.text = element_text(size = 14,color = "black"),
      axis.title.y = element_text(size = 16),
      axis.title.x = element_blank(),
      legend.position = "none"
    )
  
  print(p)
  
  # Save
  output_file <- file.path(output_dir, paste0(taxa_col, "_slope_boxplot.jpeg"))
  ggsave(output_file, plot = p, width = width, height = height, dpi = dpi)
  
  return(p)
}
plot_slope_vs_bug_presence(data = all, taxa_col = "Streptococcus_pneumoniae")
plot_slope_vs_bug_presence(data = all, taxa_col = "Hungatella_hathewayi")
plot_slope_vs_bug_presence(data = all, taxa_col = "Flavonifractor_plautii")
plot_slope_vs_bug_presence(data = all, taxa_col = "Morganella_morganii")


######6) heatmap for both HIV and slope results####
# Read in data
all_results <- read.csv(file = "./mgx/stool/results/maaslin3/species/hiv_slope/all_results.tsv",
                        header = TRUE, sep = "\t")

# Filter for significant p-values and remove "total.reads"
significant_features <- subset(all_results, qval_individual < 0.25 & metadata != "total.reads")

# Get unique features
sigfeatures <- unique(significant_features[, "feature", drop = FALSE])

# Keep results only for those significant features
sig_results <- all_results[all_results$feature %in% sigfeatures$feature, ]

# remove total_reads
sig_results <- sig_results[sig_results$metadata != "total.reads", ]

# combine with results for length_3m
# results_length3m <- read.csv(file="./mgx/stool/results/maaslin3/species/hiv_length3m/all_results.tsv",header=TRUE, sep="\t")
# results_length3m <- results_length3m[results_length3m$metadata == "childlength_3m", ]
# 
# results_length3m <- results_length3m[results_length3m$feature %in% sigfeatures, ]
# 
# sig_results <- rbind(sig_results,results_length3m)

# combine with results for length change from 3m to 24m
# results_change <- read.csv(file="./mgx/stool/results/maaslin3/species/hiv_change_3_24/all_results.tsv",header=TRUE, sep="\t")
# results_change <- results_change[results_change$metadata == "length_change_3_24", ]
# 
# results_change <- results_change[results_change$feature %in% sigfeatures$feature, ]
# 
# sig_results <- rbind(sig_results,results_change)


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


vir_cols <- viridis(3, option = "D", direction = -1)
# "#FDE725FF" "#21908CFF" "#440154FF"
col2rgb("#FDE725FF", alpha = TRUE)

# < 0.05 0.05–0.1 0.1-0.25   > 0.25 
# 0        1       11       32 

dodge <- position_dodge(width = 0.5)

p <- ggplot(sig_results, aes(x = coef, y = feature, color = qval_cat, shape = model, group = model)) +
  geom_point(position = dodge, size = 6) +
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
      Slope_length = "Infant growth rate"
    )
  )) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  theme_classic(base_size = 30) +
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
    axis.text = element_text(size = 30, color = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.x  = element_text(size = 20),
    axis.text.y  = element_text(size = 30),
    legend.title = element_text(size = 30, face = "bold"),
    legend.text  = element_text(size = 15),
    legend.position = 'bottom',
    legend.direction = 'vertical',
    legend.box = 'horizontal'
  ) +
  labs(
    x = "Coefficient (± SE)",
    y = "Feature"
  )

print(p)


ggsave(filename = "./mgx/stool/results/maaslin3/species/combine/combine.png", plot = p, width = 16, height = 12, dpi = 300)


