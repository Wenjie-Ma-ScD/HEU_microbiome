
#Purpose: HIV exposure and growth (by Wenjie Ma)#######################
#Last update date: 1/7/26

rm(list=ls())
getwd()
setwd("/Users/wm897/Dropbox (Partners HealthCare)/MGH/AC/AC/Lisa Bebell/")
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library("stringr")
library(lmerTest)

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

##1. metadata~####
metadata <- read.csv(file='./mgx/stool/data/Uganda_metadata_168.csv') 
rownames(metadata) <- metadata$id

trajdata_length <- metadata[,colnames(metadata) %in% c("id","childlength_3m","childlength_6m","childlength_9m","childlength_12m","childlength_15m","childlength_18m","childlength_21m","childlength_24m")]
trajdata_haz <- metadata[,colnames(metadata) %in% c("id","haz_3m","haz_6m","haz_9m","haz_12m","haz_15m","haz_18m","haz_21m","haz_24m")]
trajdata_weight <- metadata[,colnames(metadata) %in% c("id","childwt_3m","childwt_6m","childwt_9m","childwt_12m","childwt_15m","childwt_18m","childwt_21m","childwt_24m")]

hiv_data <- metadata[,colnames(metadata) %in% c("id","hivstatus")]

##2. random slope####
###2a. length####
# change data to long format for length
long_length <- data.table::melt(setDT(trajdata_length), id.vars = c("id"), variable.name = "time")
long_length$time2 <- sub(".*childlength_", "", long_length$time)
long_length$time2 <- sub("m", "", long_length$time2)
long_length$id <- as.character(long_length$id)
long_length$time2 <- as.numeric(as.character(long_length$time2))

long_length_hiv <- left_join(long_length,hiv_data,by="id")


summary_by_group <- long_length_hiv %>%
  group_by(hivstatus, time2) %>%
  summarise(
    n = sum(!is.na(value)),
    mean = mean(value, na.rm = TRUE),
    sd = sd(value, na.rm = TRUE),
    se = sd / sqrt(n),
    ci = 1.96 * se,
    .groups = "drop"
  )

p <- ggplot(summary_by_group, aes(time2, mean, color = hivstatus, fill = hivstatus)) +
  geom_ribbon(aes(ymin = mean - ci, ymax = mean + ci), alpha = 0.15, color = NA) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  labs(x = "Age (months)", y = "Mean length (95% CI)", color = "HIV status", fill = "HIV status") +
  theme_nature()

group_colors <- c(
  "Negative" = "#0B3C5D",  # blue
  "Positive" = "#8B0000"   # orange
)

hiv_colors <- c("#0072B2", "#D55E00")
p <- ggplot(long_length_hiv, aes(x = time2, y = value, group = id, color = hivstatus)) +
  geom_line(data = long_length_hiv,
            aes(time2, value, group = id, color = hivstatus),
            alpha = 0.8) +
  #geom_smooth(data = long_length_hiv,
              #aes(time2, value, color = hivstatus),
              #method = "loess", se = FALSE, linewidth = 1.5) +
  geom_point(alpha = 0.25, size = 1) +
  labs(x = "Age (months)", y = "Length", color = "HIV status") +
  scale_color_manual(values = hiv_colors) +
  # scale_color_brewer(palette = "Set2", name = "HIV status") +
  scale_x_continuous(
    breaks = seq(3, 24, by = 3)
  ) +
  theme_nature()+
  theme(
    legend.title = element_text(size=16, face="bold"),
    legend.position = "right")
print(p)
ggsave("./metadata/traj/traj_hiv.jpg", plot=p, width =8, height =6, dpi=300)


