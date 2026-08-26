library(mediation)
library(readxl)
library(dplyr)
library(stringr)
library(broom)
library(tidyr)
library(ggplot2)
library(patchwork)
library(readr)
library(ggalluvial)
library(paletteer)

setwd("~/Desktop/COEVOLviNG/Essentiality")

#### Run mediation analysis ####

#Essentiality score
CRISPR_gene_effect <- read.csv("~/Desktop/COEVOLviNG/Essentiality/data/CRISPR_gene_effect.csv")
#Gene expression
CCLE_expression <- read.csv("~/Desktop/COEVOLviNG/Essentiality/data/CCLE_expression.csv")
#Sample info
#sample_info <- read.csv("~/Desktop/COEVOLviNG/Essentiality/Mediation analysis/sample_info.csv")
#Shohat S1
sex_info <- read_xlsx("~/Desktop/COEVOLviNG/Essentiality/Shohat 2022 Supplementary/Supplemental_Table_S1.xlsx")
sex_info <- sex_info[-1, ]
colnames(sex_info) <- sex_info[1,]
sex_info <- sex_info[-1, ]
sex_info <- sex_info %>% rename(DepMap_ID = `DepMap ID`)
#843 cell lines from Shohat paper

head(expr[,1:20], 10)

#Remove genotype NA
sex_info <- sex_info %>%
  filter(Genotype != "NA")
table(sex_info$Genotype)
sex_info <- sex_info[,c(1,4,5:9)]

saveRDS(sex_info, "data/sex_info.rds")

#ID column names
ess <- CRISPR_gene_effect %>% rename(DepMap_ID = DepMap_ID)
expr <- CCLE_expression %>% rename(DepMap_ID = X)

#Remove numbers from gene col names
colnames(ess) <- sub("\\.\\..*", "", colnames(ess))
colnames(expr) <- sub("\\.\\..*", "", colnames(expr))

#Common cell lines in all three
common_ids <- Reduce(intersect, list(ess$DepMap_ID, expr$DepMap_ID))

#Add data
ess <- left_join(sex_info_sub, ess, by = "DepMap_ID")
expr <- left_join(sex_info_sub, expr, by = "DepMap_ID")

saveRDS(ess, "data/ess.rds")
saveRDS(expr, "data/expr.rds")

#Get a list of X and Y chr genes
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("biomaRt")
library(biomaRt)

ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
genes_Y <- getBM(
  attributes = c("hgnc_symbol", "ensembl_gene_id", "chromosome_name", "gene_biotype"),
  filters = "chromosome_name",
  values = "Y",
  mart = ensembl
)

genes_X <- getBM(
  attributes = c("hgnc_symbol", "ensembl_gene_id", "chromosome_name", "gene_biotype"),
  filters = "chromosome_name",
  values = "X",
  mart = ensembl
)

y_genes <- unique(genes_Y$hgnc_symbol)
x_genes <- unique(genes_X$hgnc_symbol)

#Check which genes in data
y_genes_present <- y_genes[y_genes %in% colnames(cn)]
#108 genes
x_genes_present <- x_genes[x_genes %in% colnames(cn)]
#984 genes


### MEDIATION ANALYSIS ###

#Genes in both datasets
metadata_cols <- c("DepMap_ID", "Biological sex", "Age", "Y ploidy", "X ploidy", "Genotype", "X_count", "Y_count")
expr_genes <- setdiff(colnames(expr), metadata_cols)
ess_genes <- setdiff(colnames(ess), metadata_cols)
gene_names <- intersect(expr_genes, ess_genes) #17,283

#Filter XX vs XY only
mediation_XXvsXY <- expr %>%
  filter(Genotype %in% c("Female_XXhet", "Male_XY")) %>%
  mutate(
    sex_binary = ifelse(Genotype == "Male_XY", 1, 0)
  )
# 223 XY, 175 XX

#Try on one gene
gene <- "TP53"

#Add expression and essentiality data
gene_data <- mediation_XXvsXY %>%
  left_join(
    expr %>%
      select(DepMap_ID, expression = all_of(gene)),
    by = "DepMap_ID"
  ) %>%
  left_join(
    ess %>%
      select(DepMap_ID, essentiality = all_of(gene)),
    by = "DepMap_ID"
  ) %>%
  filter(!is.na(expression) & !is.na(essentiality))

cat("Samples used:", nrow(gene_data), "\n")

#Mediator model: sex -> expression 
model_mediator <- lm(expression ~ sex_binary, data = gene_data)
summary(model_mediator)

#Outcome model: sex + expression -> essentiality
model_outcome <- lm(essentiality ~ sex_binary + expression, data = gene_data)
summary(model_outcome)

#Meidation analysis
med_result <- mediate(
  model_mediator,
  model_outcome,
  treat = "sex_binary",
  mediator = "expression",
  boot = TRUE,
  sims = 1000
)

summary(med_result)


#### Loop for all genes

BATCH_SIZE <- 500  
START_GENE <- 1501    
END_GENE <- 2000
BOOTSTRAP_SIMS <- 500  #Alex used 1000 but too slow
batch_genes <- gene_names[START_GENE:END_GENE]

#Df for loop
mediation_results <- data.frame(
  gene = character(),
  n_samples = integer(),
  
  #sex -> expression
  expr_sex_coef = numeric(),
  expr_sex_se = numeric(),
  expr_sex_pval = numeric(),
  expr_r_squared = numeric(),
  
  #sex + expression -> essentiality
  ess_sex_coef = numeric(),
  ess_sex_se = numeric(),
  ess_sex_pval = numeric(),
  ess_expr_coef = numeric(),
  ess_expr_se = numeric(),
  ess_expr_pval = numeric(),
  ess_r_squared = numeric(),
  
  #Mediation effects
  #Indirect effect (sex -> expression -> essentiality)
  acme_estimate = numeric(),      
  acme_ci_lower = numeric(),
  acme_ci_upper = numeric(),
  acme_pval = numeric(),
  
  #Direct effect (sex -> essentiality)
  ade_estimate = numeric(),       
  ade_ci_lower = numeric(),
  ade_ci_upper = numeric(),
  ade_pval = numeric(),
  
  #Tot effect
  total_effect = numeric(),       
  total_ci_lower = numeric(),
  total_ci_upper = numeric(),
  total_pval = numeric(),
  
  prop_mediated = numeric(),
  prop_med_ci_lower = numeric(),
  prop_med_ci_upper = numeric(),
  prop_med_pval = numeric(),
  
  stringsAsFactors = FALSE
)

for (i in 1:length(batch_genes)) {
  gene <- batch_genes[i]
  actual_gene_num <- START_GENE + i - 1
  
  #Sanity check
  if (i %% 50 == 0) {
    cat("Processing gene", actual_gene_num, "of", length(gene_names), ":", gene, "\n")
  }
  
  tryCatch({
    gene_data <- mediation_Y %>% #Change df for X chr 
      left_join(
        expr %>% 
          dplyr::select(DepMap_ID, expression = all_of(gene)),
        by = "DepMap_ID"
      ) %>%
      left_join(
        ess %>%
          dplyr::select(DepMap_ID, essentiality = all_of(gene)),
        by = "DepMap_ID"
      ) %>%
      filter(!is.na(expression) & !is.na(essentiality))
    
    #sex -> expression
    model_mediator <- lm(expression ~ chr_count, data = gene_data)
    med_summary <- summary(model_mediator)
    
    #sex + expression -> essentiality
    model_outcome <- lm(essentiality ~ chr_count + expression, data = gene_data)
    out_summary <- summary(model_outcome)
    
    #Mediation analysis
    med_result <- suppressMessages(
      mediate(
        model_mediator, 
        model_outcome,
        treat = "sex_binary", 
        mediator = "expression",
        boot = TRUE, 
        sims = BOOTSTRAP_SIMS
      )
    )
    
    med_summary_obj <- summary(med_result)
    
    #Extract results
    mediation_results <- rbind(mediation_results, data.frame(
      gene = gene,
      n_samples = nrow(gene_data),
      
      #sex -> expression model
      expr_sex_coef = coef(med_summary)[2, 1],
      expr_sex_se = coef(med_summary)[2, 2],
      expr_sex_pval = coef(med_summary)[2, 4],
      expr_r_squared = med_summary$r.squared,
      
      #sex + expression -> essentiality model
      ess_sex_coef = coef(out_summary)[2, 1],
      ess_sex_se = coef(out_summary)[2, 2],
      ess_sex_pval = coef(out_summary)[2, 4],
      ess_expr_coef = coef(out_summary)[3, 1],
      ess_expr_se = coef(out_summary)[3, 2],
      ess_expr_pval = coef(out_summary)[3, 4],
      ess_r_squared = out_summary$r.squared,
      
      #Mediation effects
      #Indirect effect
      acme_estimate = med_summary_obj$d.avg,       
      acme_ci_lower = med_summary_obj$d.avg.ci[1],
      acme_ci_upper = med_summary_obj$d.avg.ci[2],
      acme_pval = med_summary_obj$d.avg.p,
      
      #Direct effect
      ade_estimate = med_summary_obj$z.avg,        
      ade_ci_lower = med_summary_obj$z.avg.ci[1],
      ade_ci_upper = med_summary_obj$z.avg.ci[2],
      ade_pval = med_summary_obj$z.avg.p,
      
      #Tot effect
      total_effect = med_summary_obj$tau.coef,    
      total_ci_lower = med_summary_obj$tau.ci[1],
      total_ci_upper = med_summary_obj$tau.ci[2],
      total_pval = med_summary_obj$tau.p,
      
      prop_mediated = med_summary_obj$n.avg,
      prop_med_ci_lower = med_summary_obj$n.avg.ci[1],
      prop_med_ci_upper = med_summary_obj$n.avg.ci[2],
      prop_med_pval = med_summary_obj$n.avg.p,
      
      stringsAsFactors = FALSE
    ))
    
  }, error = function(e) {
    cat("Error processing gene", gene, ":", e$message, "\n")
  })
}

if (END_GENE < length(gene_names)) {
  cat("\n=== TO PROCESS NEXT BATCH ===\n")
  cat("Change START_GENE to:", END_GENE + 1, "\n")
  cat("Remaining genes:", length(gene_names) - END_GENE, "\n")}

#Save data
batch_filename <- paste0("mediation_batch_", START_GENE, "_to_", END_GENE, ".csv")
write.csv(mediation_results, batch_filename, row.names = FALSE)


#Import all batches and merge
mediation_batch_1_to_500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_1_to_500.csv")
mediation_batch_501_to_1000 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_501_to_1000.csv")
mediation_batch_1001_to_1500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_1001_to_1500.csv")
mediation_batch_1501_to_2000 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_1501_to_2000.csv")
mediation_batch_2001_to_2500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_2001_to_2500.csv")
mediation_batch_2501_to_3000 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_2501_to_3000.csv")
mediation_batch_3001_to_3500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_3001_to_3500.csv")
mediation_batch_3501_to_4000 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_3501_to_4000.csv")
mediation_batch_4001_to_4500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_4001_to_4500.csv")
mediation_batch_4501_to_5500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_4501_to_5500.csv")
mediation_batch_5501_to_6500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_5501_to_6500.csv")
mediation_batch_6501_to_7500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_6501_to_7500.csv")
mediation_batch_7501_to_8500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_7501_to_8500.csv")
mediation_batch_8501_to_9500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_8501_to_9500.csv")
mediation_batch_9501_to_10500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_9501_to_10500.csv")
mediation_batch_10501_to_11500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_10501_to_11500.csv")
mediation_batch_11501_to_12500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_11501_to_12500.csv")
mediation_batch_12501_to_13500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_12501_to_13500.csv")
mediation_batch_13501_to_14500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_13501_to_14500.csv")
mediation_batch_14501_to_15500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_14501_to_15500.csv")
mediation_batch_15501_to_16500 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_15501_to_16500.csv")
mediation_batch_16501_to_17283 <- read.csv("~/Desktop/COEVOLviNG/Essentiality/mediation_batch_16501_to_17283.csv")

all_mediation <- bind_rows(
  mediation_batch_1_to_500,
  mediation_batch_501_to_1000,
  mediation_batch_1001_to_1500,
  mediation_batch_1501_to_2000,
  mediation_batch_2001_to_2500,
  mediation_batch_2501_to_3000,
  mediation_batch_3001_to_3500,
  mediation_batch_3501_to_4000,
  mediation_batch_4001_to_4500,
  mediation_batch_4501_to_5500,
  mediation_batch_5501_to_6500,
  mediation_batch_6501_to_7500,
  mediation_batch_7501_to_8500,
  mediation_batch_8501_to_9500,
  mediation_batch_9501_to_10500,
  mediation_batch_10501_to_11500,
  mediation_batch_11501_to_12500,
  mediation_batch_12501_to_13500,
  mediation_batch_13501_to_14500,
  mediation_batch_14501_to_15500,
  mediation_batch_15501_to_16500,
  mediation_batch_16501_to_17283
)

write.csv(all_mediation, "all_mediation.csv", row.names = FALSE)
all_mediation <- read.csv("~/Desktop/COEVOLviNG/Essentiality/data/all_mediation.csv")

#### end ####

hist(all_mediation$expr_chr_pval, breaks = 200)
all_mediation$expr_chr_pval_adj <- p.adjust(all_mediation$expr_chr_pval, method = "fdr")

hist(all_mediation$ess_sex_pval, breaks = 200)
all_mediation$ess_chr_pval_adj <- p.adjust(all_mediation$ess_chr_pval, method = "fdr")

hist(all_mediation$ess_expr_pval, breaks = 200)
all_mediation$ess_expr_pval_adj <- p.adjust(all_mediation$ess_expr_pval, method = "fdr")

hist(all_mediation$acme_pval, breaks = 200) 
all_mediation$acme_pval_adj <- p.adjust(all_mediation$acme_pval, method = "fdr")

hist(all_mediation$ade_pval, breaks = 300)
all_mediation$ade_pval_adj <- p.adjust(all_mediation$ade_pval, method = "fdr")

hist(all_mediation$total_pval, breaks = 200)
all_mediation$total_pval_adj <- p.adjust(all_mediation$total_pval, method = "fdr")

hist(all_mediation$prop_med_pval, breaks = 200) #mh ok
all_mediation$prop_med_pval_adj <- p.adjust(all_mediation$prop_med_pval, method = "fdr")

# Save the adj pval results
saveRDS(all_mediation, "mediation_X_padj.rds")
all_mediation <- read.csv("~/Desktop/COEVOLviNG/Essentiality/data/all_mediation_padj.csv")

#Flip essentiality
all_mediation_ess_flip <- all_mediation %>%
  mutate(
    ess_sex_coef = -ess_sex_coef)

#### Venn diagram ####
sig_acme <- all_mediation_ess_flip %>%
  filter(acme_pval_adj < 0.05)

sig_ade <- all_mediation_ess_flip %>%
  dplyr::filter(ade_pval_adj < 0.05)

sig_TE <- all_mediation_ess_flip %>%
  filter(total_pval_adj < 0.05)

# Overlap genes
overlap_genes <- intersect(sig_TE$gene, sig_acme$gene) %>%
  setdiff(sig_ade$gene)

overlap_all3 <- Reduce(intersect, list(
  sig_ade$gene,
  sig_TE$gene,
  sig_acme$gene
))

# How many overlap
length(overlap_genes)

# Which genes overlap
overlap_genes
#### end ####

#### Distribution of coefficients ####
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("biomaRt")
library(biomaRt)

ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
genes_X <- getBM(
  attributes = c("hgnc_symbol", "ensembl_gene_id", "chromosome_name", "gene_biotype"),
  filters = "chromosome_name",
  values = "X",
  mart = ensembl
)
write.csv(genes_X, "~/Desktop/COEVOLviNG/Essentiality/data/genes_X.csv")
 
x_genes <- unique(genes_X$hgnc_symbol)

all_mediation_ess_flip$ade_estimate <- -all_mediation_ess_flip$ade_estimate
all_mediation_ess_flip$total_effect <- -all_mediation_ess_flip$total_effect

df_long_padj <- all_mediation_ess_flip %>%
  mutate(chr_group = if_else(gene %in% x_genes, "X chromosome", "Autosome")) %>%
  dplyr::select(
    gene, chr_group,
    expr_sex_coef, ess_sex_coef, ess_expr_coef, acme_estimate, ade_estimate, total_effect,
    expr_sex_pval_adj, ess_sex_pval_adj, ess_expr_pval_adj, acme_pval_adj, ade_pval_adj, total_pval_adj
  ) %>%
  pivot_longer(
    cols = c(expr_sex_coef, ess_sex_coef, ess_expr_coef, acme_estimate, ade_estimate, total_effect),
    names_to = "coef_col",
    values_to = "value"
  ) %>%
  mutate(
    pval_adj = dplyr::case_when(
      coef_col == "expr_sex_coef" ~ expr_sex_pval_adj,
      coef_col == "ess_sex_coef"  ~ ess_sex_pval_adj,
      coef_col == "ess_expr_coef" ~ ess_expr_pval_adj,
      coef_col == "acme_estimate" ~ acme_pval_adj,
      coef_col == "ade_estimate" ~ ade_pval_adj,
      coef_col == "total_effect" ~ total_pval_adj
    ),
    coef_type = dplyr::recode(
      coef_col,
      expr_sex_coef = "Expression sex coef",
      ess_sex_coef  = "Essentiality sex coef",
      ess_expr_coef = "Expr-Ess coef",
      acme_estimate = "ACME estimate",
      ade_estimate = "ADE estimate",
      total_effect = "Total Effect"
    ),
    coef_type = factor(
      coef_type,
      levels = c(
        "Expression sex coef",
        "Essentiality sex coef",
        "Expr-Ess coef",
        "ACME estimate",
        "ADE estimate",
        "Total Effect"
      )
    )
  ) %>%
  filter(pval_adj < 0.05)

coeff_density_padj <- ggplot(df_long_padj, aes(x = value, fill = chr_group, color = chr_group)) +
  geom_density(alpha = 0.4, size = 0.7) +
  facet_wrap(~ coef_type, scales = "free") +
  labs(
    x = "Coefficient value",
    y = "Density",
    fill = "Chromosome",
    color = "Chromosome",
    title = "Distributions of coefficients"
  ) +
  theme_bw() +
  theme(legend.position = "top") +
  scale_fill_manual(values = c(
    "X chromosome" = "#086E8D",
    "Autosome" = "#ED8B00"
  )) +
  scale_color_manual(values = c(
    "X chromosome" = "#086E8D",
    "Autosome" = "#ED8B00"
  )) +
  ggh4x::facetted_pos_scales(
    x = list(
      scale_x_continuous(limits = c(-1.5, 1.5), breaks = seq(-1.5, 1.5, by = 0.5)),
      scale_x_continuous(limits = c(-0.2, 0.2), breaks = seq(-0.2, 0.2, by = 0.1)),
      scale_x_continuous(limits = c(-0.2, 0.2), breaks = seq(-0.2, 0.2, by = 0.1)),
      scale_x_continuous(limits = c(-0.15, 0.15), breaks = seq(-0.15, 0.15, by = 0.1)),
      scale_x_continuous(limits = c(-0.2, 0.2), breaks = seq(-0.2, 0.2, by = 0.1)),
      scale_x_continuous(limits = c(-0.2, 0.2), breaks = seq(-0.2, 0.2, by = 0.1))
    )
  )
coeff_density_padj
ggsave("/Users/roccac2/Desktop/COEVOLviNG/Essentiality/Mediation_analysis/mediation plots/coeff_density_padj_all_coefs.pdf", coeff_density_padj, width = 12, height = 5)
#### end ####

#### Alluvial plot ####
alpha <- 0.05
gene2chrom_mash <- readRDS("~/Desktop/COEVOLviNG/Essentiality/data/gene2chrom_mash.rds")

df = all_mediation
head(gene2chrom_mash)
names(gene2chrom_mash)[2] <- "gene"

df <- left_join(df, gene2chrom_mash, by = "gene")

names(df)[38] <- "chromosome"


df_classified <- df %>%
  mutate(
    
    # X vs autosome
    chrom_group = if_else(
      chromosome %in% c("X", "chrX", 23),
      "X",
      "autosome"
    ),
    
    # Significance
    expr_sex_sig = expr_sex_pval < alpha,
    acme_sig     = acme_pval < alpha,
    ade_sig      = ade_pval < alpha,
    total_sig    = total_pval < alpha,
    
    # Expression sex-bias
    expr_sex_pattern = case_when(
      expr_sex_sig & expr_sex_coef < 0 ~ "XX_high_expr",
      expr_sex_sig & expr_sex_coef > 0 ~ "XY_high_expr",
      TRUE ~ "no_sex_bias_expr"
    )
  )


# Classify mediation mechanism
df_classified_plot <- df_classified %>%
  mutate(
    
    mechanism_group = case_when(
      
      # ACME + ADE both significant, same direction
      acme_sig & ade_sig &
        sign(acme_estimate) == sign(ade_estimate) ~
        "consistent_mediation",
      
      # ACME + ADE both significant, opposite directions
      acme_sig & ade_sig &
        sign(acme_estimate) != sign(ade_estimate) ~
        "inconsistent_mediation",
      
      # ACME significant, ADE not significant
      acme_sig & !ade_sig ~
        "pure_mediation",
      
      # ADE significant, ACME not significant
      ade_sig & !acme_sig ~
        "direct_only",
      
      # Expression sex effect significant,
      # total effect not significant,
      # and ACME not significant
      expr_sex_sig &
        !total_sig &
        !acme_sig ~
        "sex_biased_expr",
      
      # Alternative sex-biased expression category
      expr_sex_sig &
        total_sig &
        !acme_sig &
        !ade_sig ~
        "sex_biased_expr",
      
      # Neither expression nor ADE has a significant sex effect
      !expr_sex_sig &
        !ade_sig ~
        "no_sex_signal",
      
      # Anything else
      TRUE ~ "other"
    )
  )


flow_df_new <- df_classified_plot %>%
  transmute(
    chrom_group,
    axis1 = expr_sex_pattern,
    axis2 = mechanism_group
  ) %>%
  count(
    chrom_group,
    axis1,
    axis2,
    name = "n"
  ) %>%
  group_by(chrom_group) %>%
  mutate(
    prop_within_chr = n / sum(n)
  ) %>%
  ungroup() %>%
  filter(
    prop_within_chr >= 0.005 | n >= 50
  ) %>%
  mutate(
    
    axis1 = factor(
      axis1,
      levels = c(
        "XX_high_expr",
        "XY_high_expr",
        "no_sex_bias_expr"
      )
    ),
    
    axis2 = factor(
      axis2,
      levels = c(
        "no_sex_signal",
        "sex_biased_expr",
        "direct_only",
        "pure_mediation",
        "consistent_mediation",
        "inconsistent_mediation",
        "other"
      )
    )
  )


# Remove small groups
flow_df_new <- flow_df_new %>%
  group_by(chrom_group) %>%
  mutate(
    prop_within_chr = n / sum(n)
  ) %>%
  ungroup() %>%
  filter(
    prop_within_chr >= 0.01 & n >= 5
  )


# Plot
p_sex_new <- ggplot(
  flow_df_new,
  aes(
    axis1 = axis1,
    axis2 = axis2,
    y = n
  )
) +
  geom_alluvium(
    aes(fill = axis2),
    color = "darkgrey",
    linewidth = 0.1,
    alpha = 0.8
  ) +
  geom_stratum(
    width = 1/5,
    alpha = 0.95
  ) +
  geom_text(
    stat = "stratum",
    aes(label = after_stat(stratum)),
    size = 3
  ) +
  scale_x_discrete(
    limits = c(
      "Expression sex-bias",
      "Mediation mechanism"
    ),
    expand = c(.05, .05)
  ) +
  scale_fill_paletteer_d(
    "nationalparkcolors::Arches"
  ) +
  facet_wrap(
    ~ chrom_group,
    ncol = 1,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = "Number of genes",
    fill = "Mechanism",
    title = "Expression sex-bias and mediation mechanism"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(size = 11),
    strip.text = element_text(face = "bold")
  )


p_sex_new
ggsave("alluvial_sex_eff.pdf", p_sex_new, height = 8, width = 13)
