if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("variancePartition")
BiocManager::install("biomaRt")
library(biomaRt)
library(dplyr)
library(variancePartition)
library(dplyr)
library(lme4)
library(Matrix)
library(readxl)

##### Variance partitionig ####

#Essentiality score
CRISPR_gene_effect <- read.csv("~/Desktop/COEVOLviNG/Essentiality/data/CRISPR_gene_effect.csv")
#Gene expression
CCLE_expression <- read.csv("~/Desktop/COEVOLviNG/Essentiality/data/CCLE_expression.csv")
#Sample info from Shohat et al., Table S1
sex_info <- read_xlsx("~/Desktop/COEVOLviNG/Essentiality/Shohat 2022 Supplementary/Supplemental_Table_S1.xlsx")
sex_info <- sex_info[-1, ]
colnames(sex_info) <- sex_info[1,]
sex_info <- sex_info[-1, ]
sex_info <- sex_info %>% rename(DepMap_ID = `DepMap ID`)

#Remove genotype NA
sex_info <- sex_info %>%
  filter(Genotype != "NA")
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
ess <- left_join(sex_info, ess, by = "DepMap_ID")
expr <- left_join(sex_info, expr, by = "DepMap_ID")

saveRDS(ess, "data/ess.rds")
saveRDS(expr, "data/expr.rds")

#Make Matrix for expr and ess
expr_df <- as.data.frame(expr)
ess_df <- as.data.frame(ess)

rownames(expr_df) <- expr_df$DepMap_ID
rownames(ess_df) <- ess_df$DepMap_ID

expr_df<-expr_df[,-(1:7)]
ess_df<-ess_df[,-(1:7)]
dim(expr_df)
dim(ess_df)

#Make metadata file
metadata <- sex_info
metadata <- as.data.frame(metadata)

colnames(metadata)[colnames(metadata) == "Y ploidy"] <- "Y_ploidy"
colnames(metadata)[colnames(metadata) == "X ploidy"] <- "X_ploidy"

rownames(metadata) <- metadata$DepMap_ID

#Remove NA linage #ACH-000190
metadata <- metadata %>% 
  filter(!is.na(Lineage))

#Check NAs expr
na_per_sample <- rowSums(is.na(expr_df))
summary(na_per_sample)
na_per_sample[na_per_sample > 0][1:20]

bad_expr_samples <- c(
  "ACH-000047","ACH-000426","ACH-000658","ACH-001205",
  "ACH-001212","ACH-001675","ACH-001955","ACH-001956"
)

#Check NAs ess
na_per_sample <- rowSums(is.na(ess_df))
summary(na_per_sample)
na_per_sample[na_per_sample > 0][1:20]

bad_ess_samples <- c(
  "ACH-000014","ACH-000216","ACH-000901","ACH-000854"
)

#Clean expr df
expr_df_clean <- expr_df[!(rownames(expr_df) %in% bad_expr_samples), ]

#Clean ess df
ess_df_clean <- ess_df[!(rownames(ess_df) %in% bad_ess_samples), ]

#Remove bad samples from metadata
bad_samples <- union(bad_expr_samples, bad_ess_samples)

metadata_clean <- metadata[!(rownames(metadata) %in% bad_samples), ]

#Find cell lines common to all three after removing bad samples
common_ids <- Reduce(intersect, list(
  rownames(expr_df_clean),
  rownames(ess_df_clean),
  rownames(metadata_clean)
))

#Subset all three to same cell lines
expr_df_clean <- expr_df_clean[common_ids, , drop = FALSE]
ess_df_clean <- ess_df_clean[common_ids, , drop = FALSE]
metadata_clean <- metadata_clean[common_ids, , drop = FALSE]

#Make expression matrix
expr_mat <- as.matrix(expr_df_clean)

#Transpose
expr_mat_t <- t(expr_mat)
saveRDS(expr_mat_t, "data/expr_mat_t.rds")

#Make essentiality matrix
ess_mat <- as.matrix(ess_df_clean)

#Transpose
ess_mat_t <- t(ess_mat)
saveRDS(ess_mat_t, "data/ess_mat_t.rds")

#Check numbers
length(colnames(expr_mat_t))  
length(rownames(metadata_clean))
common_ids <- intersect(colnames(expr_mat_t), rownames(metadata_clean))
length(common_ids)

length(colnames(ess_mat_t))  
length(rownames(metadata_clean))
common_ids <- intersect(colnames(ess_mat_t), rownames(metadata_clean))
length(common_ids)

#Subset both to the same samples, in the same order
expr_mat_t <- expr_mat_t[, common_ids, drop = FALSE]
ess_mat_t <- ess_mat_t[, common_ids, drop = FALSE]
metadata_clean <- metadata_clean[common_ids, , drop = FALSE]

#Check missing values again
bad_vals_per_sample_expr <- colSums(!is.finite(expr_mat_t))
sum(bad_vals_per_sample_expr > 0)

bad_vals_per_sample_ess <- colSums(!is.finite(ess_mat_t))
sum(bad_vals_per_sample_ess > 0)

#Genotype and Lineage as factors
metadata_clean$Genotype <- factor(metadata_clean$Genotype)
metadata_clean$Lineage  <- factor(metadata_clean$Lineage)

#Add ploidy continuous
metadata_clean$X_copy <- dplyr::recode(metadata_clean$X_ploidy,
                                       "X"     = 1,
                                       "XX"    = 2,
                                       "XXhom" = 2) |> as.numeric()

metadata_clean$Y_copy <- dplyr::recode(metadata_clean$Y_ploidy,
                                       "Y-" = 0,
                                       "Y+" = 1) |> as.numeric()

#Check unexpected Y ploidy values
table(metadata_clean$Y_ploidy, useNA = "ifany")

#Remove samples with unknown Y copy number
metadata_clean <- metadata_clean[!is.na(metadata_clean$Y_copy), ]

#Subset matrices again after removing samples from metadata
expr_mat_t <- expr_mat_t[, rownames(metadata_clean), drop = FALSE]
ess_mat_t <- ess_mat_t[, rownames(metadata_clean), drop = FALSE]

#Final checks
dim(expr_mat_t)
dim(ess_mat_t)
dim(metadata_clean)

identical(colnames(expr_mat_t), rownames(metadata_clean))
identical(colnames(ess_mat_t), rownames(metadata_clean))

#Check remaining non-finite values
sum(!is.finite(expr_mat_t))
sum(!is.finite(ess_mat_t))

#
sex_info <- as.data.frame(sex_info)
rownames(sex_info) <- sex_info$DepMap_ID

names(sex_info)[names(sex_info) == "X ploidy"] <- "X_copy"
names(sex_info)[names(sex_info) == "Y ploidy"] <- "Y_copy"
names(sex_info)[names(sex_info) == "Biological sex"] <- "Sex"

sex_info <- sex_info %>%
  mutate(
    X_count = case_when(
      Genotype == "Female_X0" ~ 1,
      Genotype == "Female_XXhet" ~ 2,
      Genotype == "Female_XXhom" ~ 2,
      Genotype == "Male_X0" ~ 1,
      Genotype == "Male_XX" ~ 2,
      Genotype == "Male_XXY" ~ 2,
      Genotype == "Male_XY" ~ 1,
      TRUE ~ NA_real_
    ),
    Y_count = case_when(
      Genotype == "Female_X0" ~ 0,
      Genotype == "Female_XXhet" ~ 0,
      Genotype == "Female_XXhom" ~ 0,
      Genotype == "Male_X0" ~ 0,
      Genotype == "Male_XX" ~ 0,
      Genotype == "Male_XXY" ~ 1,
      Genotype == "Male_XY" ~ 1,
      TRUE ~ NA_real_
    )
  )

# Common samples
common_samples <- intersect(colnames(ess_mat_t), colnames(expr_mat_t))
ess_mat_t <- ess_mat_t[, common_samples]
expr_mat_t <- expr_mat_t[, common_samples]

# Common genes
common_genes <- intersect(rownames(ess_mat_t), rownames(expr_mat_t))
ess_mat_t <- ess_mat_t[common_genes, ]
expr_mat_t <- expr_mat_t[common_genes, ]

# Make rownames
sex_info <- as.data.frame(sex_info)
rownames(sex_info) <- sex_info$DepMap_ID

# ess_mat_t: genes x samples matrix
# expr_mat_t: genes x samples matrix (same genes + samples)
# sex_info: data.frame with rownames = samples; columns: sex, tissue, etc
stopifnot(all(rownames(ess_mat_t) %in% rownames(expr_mat_t)))
stopifnot(all(colnames(ess_mat_t) == colnames(expr_mat_t)))
stopifnot(all(colnames(ess_mat_t) %in% rownames(sex_info)))

g <- rownames(ess_mat_t)[1]
g

varPart_like_one_gene <- function(g, ess_mat_t, expr_mat_t, sex_info, min_n = 20) {
  y <- as.numeric(ess_mat_t[g, ])
  x <- as.numeric(expr_mat_t[g, ])
  
  df <- sex_info[colnames(ess_mat_t), , drop = FALSE]
  df$y <- y
  df$x <- x
  df$Genotype <- factor(df$Genotype)
  df$Lineage  <- factor(df$Lineage)
  ok <- is.finite(df$y) & is.finite(df$x) &
    is.finite(df$X_count) & is.finite(df$Y_count) &
    !is.na(df$Genotype) & !is.na(df$Lineage)
  df <- df[ok, , drop = FALSE]
  if (nrow(df) < min_n) return(NULL)
  fit <- tryCatch(
    suppressWarnings(
      lmer(y ~ x + X_count + Y_count + (1|Genotype) + (1|Lineage),
           data = df, REML = TRUE)
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  # --- Random effects + residual variances (exactly like VarCorr-based partitioning) ---
  vc <- as.data.frame(VarCorr(fit))
  v_genotype <- vc$vcov[vc$grp == "Genotype"]; if (length(v_genotype) == 0) v_genotype <- 0
  v_lineage  <- vc$vcov[vc$grp == "Lineage"];  if (length(v_lineage)  == 0) v_lineage  <- 0
  v_resid    <- vc$vcov[vc$grp == "Residual"]; if (length(v_resid)    == 0) v_resid    <- sigma(fit)^2
  # --- Fixed effect "variance explained" (supervisor logic Var(X*beta)) ---
  betas <- fixef(fit)
  v_expr  <- if ("x" %in% names(betas))      stats::var(df$x      * betas[["x"]])      else 0
  v_Xcount <- if ("X_count" %in% names(betas)) stats::var(df$X_count * betas[["X_count"]]) else 0
  v_Ycount <- if ("Y_count" %in% names(betas)) stats::var(df$Y_count * betas[["Y_count"]]) else 0
  
  v_total <- v_expr + v_Xcount + v_Ycount + v_genotype + v_lineage + v_resid
  if (!is.finite(v_total) || v_total <= 0) return(NULL)
  c(
    expr      = v_expr     / v_total,
    X_count    = v_Xcount    / v_total,
    Y_count    = v_Ycount    / v_total,
    Genotype  = v_genotype / v_total,
    Lineage   = v_lineage  / v_total,
    Residuals = v_resid    / v_total
  )
}


####### test 
genes10 <- rownames(ess_mat_t)[1:10]
res10 <- lapply(genes10, varPart_like_one_gene, ess_mat_t=ess_mat_t, expr_mat_t=expr_mat_t, sex_info=sex_info)
names(res10) <- genes10
res10


g <- rownames(ess_mat_t)[1]
varPart_like_one_gene(g, ess_mat_t, expr_mat_t, sex_info)


varPart_like <- function(ess_mat_t, expr_mat_t, sex_info, genes = rownames(ess_mat_t), min_n = 20) {
  
  res <- suppressMessages(
    suppressWarnings(
      lapply(
        genes,
        varPart_like_one_gene,
        ess_mat_t = ess_mat_t,
        expr_mat_t = expr_mat_t,
        sex_info = sex_info,
        min_n = min_n)))
  keep <- !vapply(res, is.null, logical(1))
  res <- res[keep]
  genes_kept <- genes[keep]
  vp <- do.call(rbind, res)
  rownames(vp) <- genes_kept
  vp <- vp[, c("expr", "X_count", "Y_count", "Genotype", "Lineage", "Residuals"),
           drop = FALSE]
  vp
}

set.seed(1)
genes_sub <- sample(rownames(ess_mat_t), 200)

vp_sub <- varPart_like(ess_mat_t, expr_mat_t, sex_info, genes = genes_sub, min_n = 20)

dim(vp_sub)
head(vp_sub)
colMeans(vp_sub, na.rm = TRUE)


# ---- Run ----
vp_mat <- varPart_like(ess_mat_t, expr_mat_t, sex_info, min_n = 20)

# vp_mat is your varPart-like output:
# rows = genes; cols = expr, sex, tissue, Residuals; each row sums to ~1
dim(vp_mat)
head(vp_mat)
class(vp_mat)

vp <- as.data.frame(vp_mat)

# Add chromosomes
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
g_all <- getBM(
  attributes = c("hgnc_symbol", "external_synonym", "ensembl_gene_id", "chromosome_name", "gene_biotype"),
  mart = ensembl
)
g <- g_all[g_all$chromosome_name %in% c(as.character(1:22), "X", "Y"), ]

vp$chromosome <- g$chromosome_name[match(rownames(vp), g$hgnc_symbol)]

na_genes <- is.na(vp$chromosome)
fixed_names <- gsub("\\.", "-", rownames(vp)[na_genes])

vp$chromosome[na_genes] <- g$chromosome_name[match(fixed_names, g$hgnc_symbol)]

na_genes <- is.na(vp$chromosome)
vp$chromosome[na_genes] <- g$chromosome_name[match(
  toupper(rownames(vp)[na_genes]),
  toupper(g$external_synonym)
)]
sum(is.na(vp$chromosome))
write.csv(vp, "varPart/varpart_with_chr-number.csv")

#Alex's code for plots
library(variancePartition)
library(reshape2)
library(dplyr)
library(ggplot2)
library(RColorBrewer)

gene2chrom_mash <- readRDS("~/Desktop/COEVOLviNG/Essentiality/data/gene2chrom_mash.rds")
par <- readRDS("~/Desktop/COEVOLviNG/Essentiality/data/par.rds")
vp_mat <- readRDS("~/Desktop/COEVOLviNG/Essentiality/varPart/ess_on_expr_dosage_varpartlike.rds")

v <- as.data.frame(vp_mat)
v$gene <- rownames(v)
v <- melt(v, id.vars = "gene")

v$variable <- factor(
  v$variable,
  levels = c('expr', 'Lineage', 'Y_count', 'X_count', 'Genotype'))

levels(v$variable) <- c('expr', 'Lineage', 'Y_count', 'X_count', 'Genotype')

colnames(gene2chrom_mash)[2] <- "gene"

gene2chrom_mash <- unique(gene2chrom_mash[, c("gene", "chromosome_name")])
gene2chrom_mash <- subset(gene2chrom_mash,
                          chromosome_name %in% c(as.character(1:22), "X", "Y"))
gene2chrom_mash[gene2chrom_mash$gene %in% par$external_gene_name, "chromosome_name"] <- "PAR"

vp.chrom <- merge(v, gene2chrom_mash, by = "gene")
vp.chrom$chrom2 <- ifelse(vp.chrom$chromosome_name %in% c("X", "Y", "PAR"),
                          vp.chrom$chromosome_name,
                          "Autosomal")
mean_df <- data.frame(
  v %>% group_by(variable) %>% summarise(mean = mean(value))
)
mean_df$mean <- round(mean_df$mean, 3)

g <- ggplot(v, aes(x = variable, y = value)) +
  geom_boxplot()
split_list <- split(vp.chrom, vp.chrom$variable)
ld <- layer_data(g)

outliers <- lapply(seq_along(split_list), function(i) {
  box <- ld[ld$group == i, ]
  data_i <- split_list[[i]]
  data_i[data_i$value > box$ymax, ]
})

outliers <- do.call(rbind, outliers)

install.packages("paletteer")
library(paletteer)
ordered_variables <- c("Lineage", "expr", "Genotype", "X_count", "Y_count", "NA")
pal <- paletteer::paletteer_d("nationalparkcolors::Acadia", 
                              length(ordered_variables))
pal <- as.character(pal)
names(pal) <- ordered_variables

pal["NA"] <- "#023743FF"

v$variable <- factor(v$variable, levels = ordered_variables)

p <- ggplot(v, aes(x = variable, y = value, fill = variable)) +
  geom_boxplot(outlier.alpha = 0.1, alpha = 0.6) +
  scale_fill_manual(values = pal, na.value = "#023743FF") +
  theme_bw() +  
  geom_text(
    data = mean_df,
    aes(label = mean, y = -0.02),
    size = 4
  ) +
  ylab("Proportion of variance explained") +
  geom_point(
    data = outliers,
    aes(shape = chrom2, size = chrom2)
  ) +
  scale_shape_manual(values = c(Autosomal = 1, X = 15, Y = 4, PAR = 17), name = "Chromosome Type") + #1 = circle, 15 = square, 4 = x, 17 = triangle
  scale_size_manual(values  = c(Autosomal = NA, X = 2, Y = 2, PAR = 2), guide = "none") +
  guides(fill = "none") +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1, size = 18),
    axis.title.y = element_text(size = 18),
    axis.text.y  = element_text(size = 18),
    legend.position = "right",
    axis.title.x = element_blank()
  )
p

ggsave("varPart/ess-expr_boxplot.pdf", p, width = 15, height = 6)
ggsave("ess-expr_boxplot.pdf", p, width = 11, height = 6)


outliers %>% filter(variable == "Y_count") %>% View()


x_genes_in_vp <- intersect(x_genes, rownames(vp_mat))
median(vp_mat[x_genes_in_vp, "X_count"], na.rm = TRUE)
median(vp_mat[x_genes_in_vp, "Y_count"], na.rm = TRUE)
median(vp_mat[x_genes_in_vp, "Genotype"], na.rm = TRUE)

y_genes_in_vp <- intersect(y_genes, rownames(vp_mat))
median(vp_mat[y_genes_in_vp, "X_count"], na.rm = TRUE)
median(vp_mat[y_genes_in_vp, "Y_count"], na.rm = TRUE)
median(vp_mat[y_genes_in_vp, "Genotype"], na.rm = TRUE)
