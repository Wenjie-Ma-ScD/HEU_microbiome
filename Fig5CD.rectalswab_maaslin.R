# maaslin of mom microbiome, hiv, and infant growth


rm(list=ls())
getwd()
setwd("/Users/wm897/Dropbox (Partners HealthCare)/MGH/AC/AC/Lisa Bebell/")
library(maaslin3)
library(ggrepel)

####0. load data~####
rsdata <- read.csv(file="./mgx/full_rectal_swab/data/Uganda_rectal_swab_species_filtered_nonSGB_168.csv") 

# metadata for stool 
metadata <- read.csv(file="./mgx/stool/data/Uganda_metadata_168.csv")

allrs <- merge(metadata,rsdata,by = 'id')
rownames(allrs) <- allrs$id

# left_join with random slope data
slope_length <- read.csv("./metadata/traj/slope/length_random_slope.csv")
colnames(slope_length)[colnames(slope_length) == "Intercept"]         <- "Intercept_length"
colnames(slope_length)[colnames(slope_length) == "Slope"]         <- "Slope_length"
allrs <- left_join(allrs,slope_length,by="id")
rownames(allrs) <- allrs$id

# merge with reads
reads <- read.csv(file="./mgx/full_rectal_swab/data/humann_read_and_species_count_table.tsv", header=TRUE, sep="\t")
idmap <- read.csv(file="./mgx/full_rectal_swab/data/terra_data.tsv",header=FALSE, sep="\t") 
idmap <- idmap[,1:2 ]
rownames(idmap) <- idmap$V1
rownames(idmap) <- gsub("SM-", "", rownames(idmap))

rownames(reads) <- gsub("SM-", "", reads$X..samples)

reads <- merge(idmap, reads,by='row.names')

rownames(reads) <- gsub("PACO-", "", reads$V2) 
rownames(reads) <- sub("^0+", "", rownames(reads))
rownames(reads) <- paste0("X",rownames(reads))
reads$id <- rownames(reads)
reads <- reads %>%
  dplyr::select(total.reads, total.species)


allrs <- merge(allrs,reads,by="row.names")
rownames(allrs) <- allrs[,1]
allrs <- allrs[,-1]


####1. maaslin for rs species and hiv~####
metadata_hiv <- as.data.frame(allrs[,colnames(allrs) %in% c("hivstatus","Slope_length","total.reads")])
metadata_hiv_mv <- as.data.frame(allrs[,colnames(allrs) %in% c("hivstatus","Slope_length","total.reads","age_final","c_section_new")])

metadata_hiv$hivstatus <-
  factor(metadata_hiv$hivstatus, levels = c('Negative', 'Positive'))

metadata_hiv_mv$hivstatus <-
  factor(metadata_hiv_mv$hivstatus, levels = c('Negative', 'Positive'))

options(max.print = 100000)
species <- allrs[,243:1037]


maaslin3_function <- function(metadata,name) {
  maaslin3(input_data       = species,
           input_metadata   = metadata,
           output           = paste('./mgx/full_rectal_swab/results/maaslin3/species/', '/', name,sep=''),
           normalization = 'TSS',
           transform = 'LOG',
           augment = TRUE,
           standardize = TRUE,
           max_significance = 0.25,
           median_comparison_abundance = TRUE,
           median_comparison_prevalence = FALSE,
           max_pngs=100,
           cores = 1,
           save_models = TRUE)
}
maaslin3_function(metadata_hiv,'hiv_slope')
maaslin3_function(metadata_hiv_mv,'hiv_slope_mv')


####2. vocalnol plot for both HIV and slope results~####

# Read in data
library(ggplot2)
library(ggrepel)

all_results <- read.csv(file = "./mgx/full_rectal_swab/results/maaslin3/species/hiv_slope_mv/all_results.tsv",
                        header = TRUE, sep = "\t")
all_results$log10_qval <- -log10(all_results$qval_individual)
all_results$signif <- ifelse(all_results$qval_individual < 0.25, "Significant", "Not Significant")

all_results <- all_results %>%
  mutate(category = case_when(
    qval_individual < 0.25 & coef > 0 ~ "Enriched",
    qval_individual < 0.25 & coef < 0 ~ "Depleted",
    TRUE ~ "NS"   # not significant
  ))

results_hiv_prev <- all_results[all_results$metadata=="hivstatus" & all_results$model =="prevalence",]
results_hiv_abun <- all_results[all_results$metadata=="hivstatus" & all_results$model =="abundance",]

results_slope_prev <- all_results[all_results$metadata=="Slope_length" & all_results$model =="prevalence",]
results_slope_abun <- all_results[all_results$metadata=="Slope_length" & all_results$model =="abundance",]


top_hits <- results_hiv_prev[order(results_hiv_prev$qval_individual), ][1:12, ]  # top 10 lowest q-values
top_hits <- head(top_hits, 12)

###### hiv_prev ####
p <- ggplot(results_hiv_prev, aes(x = coef, y = log10_qval)) +
  geom_point(aes(color = category), size = 3, alpha = 0.8) +
  scale_color_manual(values = c("NS" = "gray70",
                                "Enriched" = "firebrick",
                                "Depleted" = "royalblue")) +
  geom_hline(yintercept = -log10(0.25), linetype = "dashed", color = "black") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_text_repel(data = top_hits, aes(label = feature), size = 3.5) +
  labs(
    title = "HIV-associated maternal species (prevalence)",
    x = "Coefficient (Effect Size)",
    y = expression(-log[10](q-value)),
    color = "Category"
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "top",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold")
  )

ggsave(filename = "./mgx/full_rectal_swab/results/volcano/volcano_hiv_prev.png", plot = p, width = 8, height = 8, dpi = 300)


###### slope_prev ####
top_hits <- results_slope_prev[order(results_slope_prev$qval_individual), ][1:12, ]  # top 10 lowest q-values
top_hits <- head(top_hits, 12)

# Volcano plot
p <- ggplot(results_slope_prev, aes(x = coef, y = log10_qval)) +
  geom_point(aes(color = category), size = 3, alpha = 0.8) +
  scale_color_manual(values = c("NS" = "gray70",
                                "Enriched" = "firebrick",
                                "Depleted" = "royalblue")) +
  geom_hline(yintercept = -log10(0.25), linetype = "dashed", color = "black") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_text_repel(data = top_hits, aes(label = feature), size = 3.5, max.overlaps = 10) +
  labs(
    title = "Growth-associated maternal species (prevalence)",
    x = "Coefficient (Effect Size)",
    y = expression(-log[10](q-value)),
    color = "Category"
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "top",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold")
  )

ggsave(filename = "./mgx/full_rectal_swab/results/volcano/volcano_slope_prev.png", plot = p, width = 8, height = 8, dpi = 300)

###### hiv_abun ####

top_hits <- results_hiv_abun[order(results_hiv_abun$qval_individual), ][1:10, ]  # top 10 lowest q-values
top_hits <- head(top_hits, 10)

# Volcano plot
p <- ggplot(results_hiv_abun, aes(x = coef, y = log10_qval)) +
  geom_point(aes(color = category), size = 3, alpha = 0.8) +
  scale_color_manual(values = c("NS" = "gray70",
                                "Enriched" = "firebrick",
                                "Depleted" = "royalblue")) +
  geom_hline(yintercept = -log10(0.25), linetype = "dashed", color = "black") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_text_repel(data = top_hits, aes(label = feature), size = 3.5, max.overlaps = 10) +
  labs(
    title = "HIV-associated maternal species (abundance)",
    x = "Coefficient (Effect Size)",
    y = expression(-log[10](q-value)),
    color = "Category"
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "top",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold")
  )

ggsave(filename = "./mgx/full_rectal_swab/results/volcano/volcano_hiv_abun.png", plot = p, width = 8, height = 8, dpi = 300)

####


###### slope_abun ####

top_hits <- results_slope_abun[order(results_slope_abun$qval_individual), ][1:10, ]  # top 10 lowest q-values
top_hits <- head(top_hits, 10)

# Volcano plot
p <- ggplot(results_slope_abun, aes(x = coef, y = log10_qval)) +
  geom_point(aes(color = category), size = 3, alpha = 0.8) +
  scale_color_manual(values = c("NS" = "gray70",
                                "Enriched" = "firebrick",
                                "Depleted" = "royalblue")) +
  geom_hline(yintercept = -log10(0.25), linetype = "dashed", color = "black") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_text_repel(data = top_hits, aes(label = feature), size = 3.5, max.overlaps = 10) +
  labs(
    title = "Growth-associated maternal species (abundance)",
    x = "Coefficient (Effect Size)",
    y = expression(-log[10](q-value)),
    color = "Category"
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "top",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold")
  )

ggsave(filename = "./mgx/full_rectal_swab/results/volcano/volcano_slope_abun.png", plot = p, width = 8, height = 8, dpi = 300)

####2a. hiv associations - barplot~####

#GGB79770_SGB15022
#Prevotella_bergensis

library(ggplot2)
library(dplyr)
library(patchwork)
library(viridis)

plot_prevalence_density <- function(taxa_col,output_dir = ".", dpi = 300, width = 4, height = 6){
  data <- allrs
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
    labs( title = taxa_col,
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
      plot.title = element_text( size = 16,face="bold", hjust=0.5)
  )
  print(plot1)
  
  # Save to JPEG
  output_file <- file.path(output_dir, paste0(taxa_col, ".jpeg"))
  ggsave(output_file, plot = plot1, width = width, height = height, dpi = dpi)
  
  return(plot1)
}

# Apply to multiple taxa
taxa_list <- c("GGB79770_SGB15022","Prevotella_bergensis")

# Directory to save the plots
output_dir <- "./mgx/full_rectal_swab/results/maaslin3/species/hiv_prevalence"
if (!dir.exists(output_dir)) dir.create(output_dir)

# Loop through and apply the function
for (taxa in taxa_list) {
  plot_prevalence_density(taxa_col = taxa, output_dir = output_dir)
}

####2b. slope associations - boxplot for prevalence~####
# Function to generate boxplot based on presence/absence of a given bug
plot_slope_vs_bug_presence <- function(data, taxa_col, output_dir = "./mgx/full_rectal_swab/results/maaslin3/species/slope_prevalence", width = 4, height = 6, dpi = 300) {
  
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
plot_slope_vs_bug_presence(data = allrs, taxa_col = "Bacteroides_uniformis")
plot_slope_vs_bug_presence(data = allrs, taxa_col = "GGB51441_SGB71759")




