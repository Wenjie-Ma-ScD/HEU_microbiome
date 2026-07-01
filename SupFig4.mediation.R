# mediation effects of infant microbiome on maternal HIV and growth slope ####
# no evidence of infant microbiome (MDS1/MDS2) mediates the effects of HIV on growth slope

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

library(mediation)
library(ggplot2)

###################################################################################
# mediation effects of infant microbiome or maternal microbiome on growth slope ####
all <- read.csv(file="./mgx/stool/data/Uganda_all_168.csv")
rownames(all) <- all$id

ord.scores <- read.csv(file = "./mgx/stool/data/sample.scores.csv")
rownames(ord.scores) <- ord.scores[,1]
ord.scores <- ord.scores[,-1]
ord.scores$id <- rownames(ord.scores)

test <- merge(all,ord.scores,by="id")
test$hivstatus <- as.factor(test$hivstatus)

# maternal pcoa
rs.ord.scores <- read.csv(file = "./mgx/full_rectal_swab/data/pco.scores.sample.csv")
library(dplyr)
rs.ord.scores <- rs.ord.scores %>%
  rename(
    id = X,
    MDS1_rs = MDS1,
    MDS2_rs = MDS2
  )
test <- merge(test,rs.ord.scores,by='id')


mediators   <- c("MDS1", "MDS2", "MDS1_rs", "MDS2_rs")
outcome_var <- "Slope_length"
covars <- c("age_final", "c_section_new")

# make sure mediators is a character vector
mediators <- as.character(mediators)

# ---- helper to extract summary numbers from a mediate object ----
tidy_mediate <- function(med_out) {
  tibble(
    Effect   = c("ACME", "ADE", "Total Effect", "Prop. Mediated"),
    Estimate = c(med_out$d0,   med_out$z0,   med_out$tau.coef, med_out$n0),
    CI_low   = c(med_out$d0.ci[1], med_out$z0.ci[1], med_out$tau.ci[1], med_out$n0.ci[1]),
    CI_high  = c(med_out$d0.ci[2], med_out$z0.ci[2], med_out$tau.ci[2], med_out$n0.ci[2]),
    p_value  = c(med_out$d0.p, med_out$z0.p, med_out$tau.p, med_out$n0.p)
  )
}

results_list <- vector("list", length(mediators))


# ---- FIX treatment/control warning (see section 2 below) ----
lv <- levels(factor(test$hivstatus))
control_val <- lv[1]
treat_val   <- lv[2]

# ---- run all mediators ----
for (i in seq_along(mediators)) {
  med_name <- mediators[i]
  model.M <- lm(reformulate(c("hivstatus", covars), response = med_name), data = test)
  #model.Y <- lm(as.formula(paste(outcome_var, "~ hivstatus +", med_name)), data = test)
  model.Y <- lm(reformulate(c("hivstatus", med_name, covars), response = outcome_var), data = test)
  
  med_out <- mediate(
    model.M, model.Y,
    treat = "hivstatus",
    mediator = med_name,
    control.value = control_val,
    treat.value   = treat_val,
    boot = TRUE, sims = 5000
  )
  
  results_list[[i]] <- tidy_mediate(med_out) %>%
    mutate(Mediator = med_name, Outcome = outcome_var)
}

results <- bind_rows(results_list)

results <- results %>%
  mutate(
    Sample = case_when(
      Mediator %in% c("MDS1", "MDS2") ~ "Infant",
      Mediator %in% c("MDS1_rs", "MDS2_rs") ~ "Mother",
      TRUE ~ "Other"
    ),
    Mediator = recode(
      Mediator,
      "MDS1"    = "Infant PCoA1",
      "MDS2"    = "Infant PCoA2",
      "MDS1_rs" = "Maternal PCoA1",
      "MDS2_rs" = "Maternal PCoA2"
    ),
    # optional: set order
    Sample = factor(Sample, levels = c("Infant", "Mother")),
    Mediator = factor(Mediator, levels = c("Infant PCoA1","Infant PCoA2","Maternal PCoA1","Maternal PCoA2"))
  )

results$Effect <- factor(
  results$Effect,
  levels = c("ACME","ADE","Total Effect","Prop. Mediated"),
  labels = c(
    "Indirect effect\n(ACME)",
    "Direct effect\n(ADE)",
    "Total effect",
    "Proportion\nmediated"
  )
)

heatmap_df <- results %>%
  mutate(sig = case_when(
    p_value < 0.01  ~ "***",
    p_value < 0.05  ~ "**",
    p_value < 0.1   ~ "*",
    TRUE ~ ""
  ))

p <- ggplot(heatmap_df, aes(x = Mediator, y = Effect, fill = Estimate)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(aes(label = sig), size = 10) +
  facet_grid(. ~ Sample, scales = "free_x", space = "free_x") +
  scale_fill_distiller(
    palette   = "RdBu",
    direction = -1,
    limits    = c(-0.3, 0.3),
    oob       = scales::squish,
    name      = "Estimate"
  )+
  scale_y_discrete(limits = rev) +
  theme_nature()+
  theme(legend.position = "right",    
        legend.box = "horizontal",        # <<< STACK LEGENDS VERTICALLY
        legend.direction = "vertical",
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 14,face="bold")) 
print(p)
ggsave(filename = "./mgx/full_rectal_swab/results/mediation/mediation.png", plot = p, width = 10, height = 6, dpi = 300)

# save output
write.csv(heatmap_df,file = "./mgx/full_rectal_swab/results/mediation/mediation.csv")
























