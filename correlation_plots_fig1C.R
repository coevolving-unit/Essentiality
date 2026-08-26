library(readxl)
library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)
library(purrr)

setwd("~/Desktop/COEVOLviNG/Essentiality/data")

#Import Essentiality and Expression datasets
expression <- read_excel("expression.xlsx")
view(expression)
essentiality <- read_excel("essentiality.xlsx")
view(essentiality)

merged <- inner_join(expression, essentiality, by = "Gene", suffix = c("_expr", "_ess"))

#Genes exclded because not in both df
genes_excluded_expr <- anti_join(expression, essentiality, by = "Gene")
genes_excluded_ess <- anti_join(essentiality, expression, by = "Gene")

#Remame cols
merged <- merged %>% rename(Chr = Chr_expr)
merged<-merged[,-14]

#Long df FC
long_df_FC <- merged %>%
  dplyr::select(
    Gene, Chr, Located_in_PAR, XCI_status,
    FC_XXvsXY_expr, FC_XXvsXY_ess,
    FC_Y_expr, FC_Y_ess,
    FC_X_expr, FC_X_ess
  ) %>%
  pivot_longer(
    cols = starts_with("FC_"),
    names_to = c("Contrast", ".value"),
    names_pattern = "FC_(.*)_(.*)"
  ) %>%
  rename(Expr_FC = expr, Ess_FC = ess) %>%
  mutate(
    Abs_Expr_FC = abs(Expr_FC),
    Abs_Ess_FC = abs(Ess_FC),
    Contrast = recode(Contrast, 
                      "XXvsXY" = "XX vs XY",
                      "Y" = "Y effect",
                      "X" = "X effect")
  )


#Long df FDR
long_df_FDR <- merged %>%
  dplyr::select(
    Gene, Chr, Located_in_PAR, XCI_status,
    FDR_XXvsXY_expr, FDR_XXvsXY_ess,
    FDR_Y_expr, FDR_Y_ess,
    FDR_X_expr, FDR_X_ess
  ) %>%
  pivot_longer(
    cols = starts_with("FDR_"),
    names_to = c("Contrast", ".value"),
    names_pattern = "FDR_(.*)_(.*)"
  ) %>%
  rename(Expr_FDR = expr, Ess_FDR = ess) %>%
  mutate(
    Contrast = recode(Contrast, 
                      "XXvsXY" = "XX vs XY",
                      "Y" = "Y effect",
                      "X" = "X effect")
  )


long_df_FDR_selected <- long_df_FDR %>%
  dplyr::select(Gene, Contrast, Expr_FDR, Ess_FDR)
long_df_FC_FDR <- long_df_FC %>%
  left_join(long_df_FDR_selected, by = c("Gene", "Contrast"))

#Now use long_df_FC_FDR to make plots
#Just filter by contrast

#Filter by contrast and flip
df_flip_XXvsXY <- long_df_FC_FDR %>%
  filter(Contrast == "XX vs XY") %>%
  mutate(
    Expr_FC = -Expr_FC, #flip so positive = XX > XY / XX > X0 / Y+ > Y0
    GeneSet = case_when(
      Chr == "X" & XCI_status == "Escape" ~ "XCI escape",
      Chr == "X" ~ "X chromosome",
      !(Chr %in% c("X", "Y")) ~ "Autosomal",
      TRUE ~ "Other"
    )
  )


# Correlation plots
testis_HPA <- read.delim("~/Desktop/COEVOLviNG/Essentiality/Gene sets/testis_elevated_HPA.tsv")

# All genes with expression or essentiality FDR < 0.2
all_genes_FDR02 <- df_flip_XXvsXY %>%
  filter(
    Expr_FDR < 0.2 | Ess_FDR < 0.2
  )

# Testis-elevated genes
testis_genes <- testis_HPA$Gene

testis_all <- df_flip_XXvsXY %>%
  filter(
    Gene %in% testis_genes
  )

# All genes, FDR < 0.2 - plot
x <- all_genes_FDR02$Expr_FC
y <- all_genes_FDR02$Ess_FC

# Remove missing values for correlation
keep <- complete.cases(x, y)
x <- x[keep]
y <- y[keep]

# stats
pearson_all <- cor.test(x, y, method = "pearson")
spearman_all <- cor.test(x, y, method = "spearman")

# Percent concordant
idx <- x != 0 & y != 0

percent_concordant_all <- mean(
  sign(x[idx]) == sign(y[idx])
) * 100

# Binomial test
n_total_all <- sum(idx)
n_concordant_all <- sum(
  sign(x[idx]) == sign(y[idx])
)

binomial_all <- binom.test(
  n_concordant_all,
  n_total_all,
  p = 0.5
)

fit_all <- lm(y ~ x)

# Plot
plot_all_genes_FDR02 <- ggplot(
  data.frame(x = x, y = y),
  aes(x = x, y = y)
) +
  geom_point(alpha = 0.5, size = 1) +
  geom_abline(
    intercept = coef(fit_all)[1],
    slope = coef(fit_all)[2],
    color = "red",
    linewidth = 1
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "gray"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray"
  ) +
  labs(
    x = "Expression FC (positive = XX > XY)",
    y = "Essentiality FC (positive = XX > XY)",
    title = "All genes - XX vs XY",
    subtitle = paste0(
      "N = ", length(x),
      ", Pearson r = ", round(pearson_all$estimate, 3),
      ", p = ", signif(pearson_all$p.value, 3),
      ", Spearman r = ", round(spearman_all$estimate, 3),
      ", p = ", signif(spearman_all$p.value, 3),
      "\n% concordant = ", round(percent_concordant_all, 1), "%",
      ", Binomial p = ", signif(binomial_all$p.value, 3)
    )
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold")
  )


# All testis-elevated genes - plot
x <- testis_all$Expr_FC
y <- testis_all$Ess_FC

# Remove missing values for correlation
keep <- complete.cases(x, y)
x <- x[keep]
y <- y[keep]

# stats
pearson_testis <- cor.test(x, y, method = "pearson")
spearman_testis <- cor.test(x, y, method = "spearman")

# Percent concordant
idx <- x != 0 & y != 0

percent_concordant_testis <- mean(
  sign(x[idx]) == sign(y[idx])
) * 100

# Binomial test
n_total_testis <- sum(idx)
n_concordant_testis <- sum(
  sign(x[idx]) == sign(y[idx])
)

binomial_testis <- binom.test(
  n_concordant_testis,
  n_total_testis,
  p = 0.5
)

fit_testis <- lm(y ~ x)

# Plot
plot_testis <- ggplot(
  data.frame(x = x, y = y),
  aes(x = x, y = y)
) +
  geom_point(alpha = 0.5, size = 1) +
  geom_abline(
    intercept = coef(fit_testis)[1],
    slope = coef(fit_testis)[2],
    color = "red",
    size = 1
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "gray"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray"
  ) +
  labs(
    x = "Expression FC (positive = XX > XY)",
    y = "Essentiality FC (positive = XX > XY)",
    title = "Testis-elevated genes - XX vs XY",
    subtitle = paste0(
      "N = ", length(x),
      ", Pearson r = ", round(pearson_testis$estimate, 3),
      ", p = ", signif(pearson_testis$p.value, 3),
      ", Spearman r = ", round(spearman_testis$estimate, 3),
      ", p = ", signif(spearman_testis$p.value, 3),
      "\n% concordant = ", round(percent_concordant_testis, 1), "%",
      ", Binomial p = ", signif(binomial_testis$p.value, 3)
    )
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold")
  )


