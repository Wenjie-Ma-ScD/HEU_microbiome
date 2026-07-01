# Purpose: maternal microbiome alpha diversity by HIV
# by: Wenjie Ma
# Last update date: 6/11/26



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

theme_set(theme_nature())
hiv_colors <- c("#0072B2", "#D55E00")

library(vegan)
library(ggplot2)
library(gridExtra)


####1. pcoa of mom species according to hiv####

rsdata <- read.csv('./mgx/full_rectal_swab/data/Uganda_rectal_swab_species_filtered_nonSGB_168.csv')
rownames(rsdata) <- rsdata$id
rsdata <- rsdata[,-1]

####2. alpha-diversity of mom species according to hiv####
shannon <- as.data.frame(diversity(rsdata,"shannon"))
colnames(shannon) <- "shannon"

richness <- as.data.frame(specnumber(rsdata))
colnames(richness) <- "richness"

simp <- as.data.frame(diversity(rsdata, "simpson"))
colnames(simp) <- "simp"

alpha <- cbind(shannon,richness,simp)
rownames(alpha) <- alpha$id

all <- merge(ord.scores.meta,alpha,by="row.names")
rownames(all) <- all[,1]
all[,1] <- NULL


spl <- split(all$shannon, all$hivstatus)
pv <- ks.test(spl$Positive, spl$Negative)$p.value
print(pv) #0.29

spl <- split(all$richness, all$hivstatus)
pv <- ks.test(spl$Positive, spl$Negative)$p.value
print(pv) #0.017

spl <- split(all$simp, all$hivstatus)
pv <- ks.test(spl$Positive, spl$Negative)$p.value
print(pv) #0.25

# boxplot for richness
library(ggpubr)
p <- ggplot(all, aes(x = hivstatus , y = richness, fill = hivstatus)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(aes(fill = hivstatus),width = 0.1, size = 3, color = "black", alpha = 0.5, shape=21) +
  #scale_fill_brewer(palette = "Set2", name = "HIV status")+
  scale_fill_manual(values=hiv_colors,name = "HIV status")+
  theme_nature()+
  labs( y = "Richness", x = "HIV") +
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("Negative", "Positive")),
    size=3
  )
ggsave("./mgx/full_rectal_swab/results/richness_hiv.jpg", plot=p, width =6, height =6, dpi=300)


####3. pcoa of infant stool vs. mom ####
rsdata <- read.csv('./mgx/full_rectal_swab/data/Uganda_rectal_swab_species_filtered_nonSGB_168.csv')
rownames(rsdata) <- paste(rsdata$id,"rs",sep="_")
rsdata <- rsdata[,-1]

infantdata <- read.csv('./mgx/stool/data/Uganda_species_filtered.csv')
rownames(infantdata) <- paste(infantdata$id,"infant",sep="_")
infantdata <- infantdata[,-1]

all_cols <- union(colnames(rsdata), colnames(infantdata)) #843
common_cols <- intersect(colnames(rsdata), colnames(infantdata)) #50
df1 <- rsdata
df2 <- infantdata

# Pad df1 with 0s for columns it doesn't have
for (cl in setdiff(all_cols, colnames(df1))) {
  df1[[cl]] <- 0
}

for (cl in setdiff(all_cols, colnames(df2))) {
  df2[[cl]] <- 0
}

# Put columns in same order
df1 <- df1[, all_cols]
df2 <- df2[, all_cols]

df_combine <- rbind(df1,df2)


bugs_pcoa <- df_combine

#samples in rows
bugs_pcoa <- capscale(bugs_pcoa ~ 1, distance = 'bray') 
variance.bugs <- head(eigenvals(bugs_pcoa)/sum(eigenvals(bugs_pcoa)))
x_variance.bugs <- as.integer(variance.bugs[1]*100) #38
y_variance.bugs <- as.integer(variance.bugs[2]*100) #6

# sample scores
ord.scores <- as.data.frame(scores(bugs_pcoa, display = "sites"))

# bug scores
ord.bug.scores <- as.data.frame(scores(bugs_pcoa, display = "species") )

ord.scores$sample <- gsub(".*?_", "", rownames(ord.scores))
ord.scores$sample <- factor(ord.scores$sample,
                            levels = c("rs", "infant"),
                            labels = c("mom", "infant"))

plot <- ggplot(ord.scores, aes_string(x='MDS1', y='MDS2',fill='sample')) +
  geom_point(size = 5, alpha = 0.9, color='black',shape=21,stroke=1.2) +
  #scale_fill_brewer(palette = "Set2", name = "Sample")+
  scale_fill_manual(values = c("#1F77B4", "#B00000"),name="Sample")+
  theme_nature() +
  theme(
    legend.text = element_text(size=14), 
    legend.title = element_text(size=16, face="bold"),
    legend.position = 'right', legend.direction = 'vertical', legend.box = 'horizontal',
    plot.title = element_text( size = 20, face="bold", hjust=0.5))+
  # Axis labels with formatted variance
  xlab(paste0("PCo1 (", format(x_variance.bugs, digits = 2, nsmall = 1), "%)")) +
  ylab(paste0("PCo2 (", format(y_variance.bugs, digits = 2, nsmall = 1), "%)")) 
  # Adjust aspect ratio for better visualization
  #coord_fixed(ratio = 1)
print(plot)
ggsave("./mgx/full_rectal_swab/results/pcoa_rs_infant.jpg", plot=plot, width =7, height =6, dpi=300)

####4. pcoa of mom pathways according to hiv####

rs_path <- read.csv('./mgx/full_rectal_swab/data/Uganda_rectal_swab_path_filtered.csv')
rownames(rs_path) <- rs_path$id
rs_path <- rs_path[,-1]

bugs_pcoa <- rs_path

#samples in rows
bugs_pcoa <- capscale(bugs_pcoa ~ 1, distance = 'bray') 
variance.bugs <- head(eigenvals(bugs_pcoa)/sum(eigenvals(bugs_pcoa)))
x_variance.bugs <- as.integer(variance.bugs[1]*100) #29
y_variance.bugs <- as.integer(variance.bugs[2]*100) #16

# sample scores
ord.scores <- as.data.frame(scores(bugs_pcoa, display = "sites"))
ord.scores$id <- rownames(ord.scores)

# bug scores
ord.bug.scores <- as.data.frame(scores(bugs_pcoa, display = "species") )

all <- read.csv('./mgx/stool/data/Uganda_all_168.csv')

ord.scores.meta <- merge(ord.scores,all,by="id") #164

library(ggforce)
library(viridis)

hiv_colors <- c("#0072B2", "#D55E00")
plot <- ggplot(ord.scores.meta, aes_string(x='MDS1', y='MDS2',fill='hivstatus')) +
  geom_point(size = 5, alpha = 0.9, color='black',shape=21,stroke=1.2) +
  #scale_fill_brewer(palette = "Set2", name = "HIV status")+
  scale_fill_manual(values=hiv_colors,name = "HIV status")+
  theme_nature() +
  theme(
    legend.text = element_text(size=14), 
    legend.title = element_text(size=16, face="bold"),
    legend.position = 'right', legend.direction = 'vertical', legend.box = 'horizontal',
    plot.title = element_text( size = 20, face="bold", hjust=0.5))+
  # Axis labels with formatted variance
  xlab(paste0("PCo1 (", format(x_variance.bugs, digits = 2, nsmall = 1), "%)")) +
  ylab(paste0("PCo2 (", format(y_variance.bugs, digits = 2, nsmall = 1), "%)")) +
  # Adjust aspect ratio for better visualization
  coord_fixed(ratio = 1)

ggsave("./mgx/full_rectal_swab/results/pcoa_path_hiv.jpg", plot=plot, width =7, height =6, dpi=300)

# outliers of MDS1 had low humann reads

rownames(ord.scores.meta) <- ord.scores.meta$id
rs_path_permanova <- rs_path[rownames(ord.scores.meta),]
hiv_rs <- as.data.frame(adonis2(rs_path_permanova ~ hivstatus, data = ord.scores.meta, permutations = 999, method = "bray"))
#R2=0.01827217,p=0.001

####5. alpha-diversity of mom pathways according to hiv####
shannon <- as.data.frame(diversity(rs_path,"shannon"))
colnames(shannon) <- "shannon"

richness <- as.data.frame(specnumber(rs_path))
colnames(richness) <- "richness"

simp <- as.data.frame(diversity(rs_path, "simpson"))
colnames(simp) <- "simp"

alpha <- cbind(shannon,richness,simp)
rownames(alpha) <- rownames(shannon)

all <- merge(ord.scores.meta,alpha,by="row.names")
rownames(all) <- all[,1]
all[,1] <- NULL


spl <- split(all$shannon, all$hivstatus)
pv <- ks.test(spl$Positive, spl$Negative)$p.value
print(pv) #0.14

spl <- split(all$richness, all$hivstatus)
pv <- ks.test(spl$Positive, spl$Negative)$p.value
print(pv) #0.60

spl <- split(all$simp, all$hivstatus)
pv <- ks.test(spl$Positive, spl$Negative)$p.value
print(pv) #0.08