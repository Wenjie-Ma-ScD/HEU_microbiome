
#Purpose: HIV exposure and growth (by Wenjie Ma)#######################
#Last update date: 8/12/25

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

# Fit a model with random slopes
model_random_slope <- lmer(value ~ time2 + (time2 | id), data = long_length)
summary(model_random_slope)
#model failed to converge, scale time variable
long_length$time2_scaled <- scale(long_length$time2)
model_random_slope <- lmer(value ~ time2_scaled + (time2_scaled | id), data = long_length)

# Extract random slopes
random_effects_slopes <- coef(model_random_slope)$id

# Prepare for ggplot
random_effects_slopes_df <- data.frame(
  id = rownames(random_effects_slopes),
  Intercept = random_effects_slopes[, "(Intercept)"],
  Slope = random_effects_slopes[, "time2_scaled"]
)

# rank slope from max to min
random_effects_slopes_sort <- random_effects_slopes_df[order(-random_effects_slopes_df$Slope),]
# Sort random effects from max to min
random_effects_slopes_sort <- random_effects_slopes_df %>%
  arrange(desc(Slope)) %>%
  mutate(id = factor(id, levels = id))  # Ensure IDs are ordered for plotting

# Plot slopes
p <- ggplot(random_effects_slopes_sort, aes(x = id, y = Slope)) +
  geom_point(color = "red", size = 3) +
  geom_line(aes(group = 1), linetype = "dashed", color = "red") +
  labs(x = "Infant ID", y = "Random Slope") +
  theme_nature()+
  theme(
    axis.text.x = element_text(size = 4, color = "black",angle = 90, hjust = 1)
  )
print(p)
ggsave("./metadata/traj/slope/length_random_slope.jpg", plot=p, width =7, height =6, dpi=300)
write.csv(random_effects_slopes_sort, "./metadata/traj/slope/length_random_slope.csv", row.names = FALSE)

all <- read.csv(file = "./mgx/stool/data/Uganda_all_168.csv")
rownames(all) <- all$id

all$hivstatus <- factor(all$hivstatus)

# Order IDs within group
random_effects_slopes_sort <- all %>%
  arrange(hivstatus, desc(Slope_length)) %>%
  group_by(hivstatus) %>%
  mutate(id = factor(id, levels = id)) %>%
  ungroup()

# Compute mean slope per group
group_means <- random_effects_slopes_sort %>%
  group_by(hivstatus) %>%
  summarise(mean_slope = mean(Slope_length, na.rm = TRUE))

wilcox_result <- wilcox.test(Slope_length ~ hivstatus, data = random_effects_slopes_sort)
p_value <- wilcox_result$p.value

cols <- c("Negative" = "#0072B2",
          "Positive" = "#D55E00")


p <- ggplot(random_effects_slopes_sort, aes(x = id, y = Slope_length, color=hivstatus)) +
  geom_point(size = 3) +
  geom_hline(data = group_means,
             aes(yintercept = mean_slope, color=hivstatus),
             linetype = "dashed",
             linewidth = 0.6) +
  facet_wrap(~ hivstatus, scales = "free_x") +
  labs(
    #title = "Random Effects (Slopes) by Group",
    x = "ID (ordered within group)",
    y = "Length growth rate"
  ) +
  theme_nature() +
  theme(
    axis.text.x = element_text(size = 4, color = "black",angle = 90, hjust = 1)
  )+
  scale_color_manual(values = cols)
print(p)
ggsave("./metadata/traj/slope/length_random_slope_length_byHIV.jpg", plot=p, width =8, height =6, dpi=300)

