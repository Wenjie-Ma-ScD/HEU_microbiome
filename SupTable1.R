# Supplemental Table 1
rm(list=ls())
getwd()
setwd("/Users/wm897/Dropbox (Partners HealthCare)/MGH/AC/AC/Lisa Bebell/")

library(tableone)
all <- read.csv(file="./mgx/stool/data/Uganda_all_168.csv")
rownames(all) <- all$id

vars <- c("age_final", "c_section_new", "neonate_admit", "matbf_3m", "abx_rec","childabx_3m_new","childlength_3m","childwt_3m","childhc_3m")
all$hivstatus <- factor(all$hivstatus)
catvars <- c("c_section_new", "neonate_admit", "matbf_3m", "abx_rec","childabx_3m_new")

table1 <- CreateTableOne(vars = vars,
                         strata = "hivstatus",
                         data = all,
                         factorVars = catvars)

table1_df <- print(table1)
write.csv(table1_df, "./metadata/Table1.csv", row.names = TRUE)

