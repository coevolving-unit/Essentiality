library(dplyr)
library(tidyverse)

# use df_flip_XXvsXY from correlations script
testis_elevated_HPA <- read.delim("~/Desktop/COEVOLviNG/Essentiality/Gene sets/testis_elevated_HPA.tsv")
sb = df_flip_XXvsXY

# --- Step 1: bin genes by magnitude AND direction of expression fold-change ---
sb <- sb %>%
  mutate(
    expr_direction = ifelse(Expr_FC > 0, "Higher in XX", "Higher in XY"),
    expr_magnitude = case_when(
      Abs_Expr_FC < 0.1  ~ "Small (<0.1)",
      Abs_Expr_FC < 0.25 ~ "Moderate (0.1-0.25)",
      TRUE  ~ "Large (>0.25)"      ),
    expr_magnitude = factor(expr_magnitude, levels = c(
      "Small (<0.1)", "Moderate (0.1-0.25)", "Large (>0.25)"
    )),
    expr_pattern = paste(expr_direction, "-", expr_magnitude)
  )

# --- Step 2: essentiality pattern (direction x significance), unchanged ---
sb <- sb %>%
  mutate(
    ess_direction = ifelse(Ess_FC > 0, "Higher in XX", "Higher in XY"),
    ess_sig = ifelse(Ess_FDR < 0.2, "Significant", "Not significant"),
    ess_pattern = paste(ess_direction, "-", ess_sig)
  )

# --- Plot 3: essentiality pattern WITHIN each expr_direction x magnitude combination ---
all_genes <- sb %>%
  count(expr_direction, expr_magnitude, ess_pattern) %>%
  group_by(expr_direction, expr_magnitude) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  ggplot(aes(x = expr_magnitude, y = prop, fill = ess_pattern)) +
  geom_col(position = "stack") +
  facet_wrap(~expr_direction) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c(
    "Higher in XX - Significant"     = "#185FA5",
    "Higher in XX - Not significant" = "#B5D4F4",
    "Higher in XY - Significant"     = "#993C1D",
    "Higher in XY - Not significant" = "#F0997B"
  )) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1)) +
  labs(
    x = "Expression fold-change magnitude",
    y = "Proportion of genes",
    fill = "Essentiality pattern",
    title = "All genes" # Essentiality pattern by expression direction and magnitude
  )

# re run for testis genes
sb <- sb[sb$Gene %in% testis_elevated_HPA$Gene, ]

testis_genes <- sb %>%
  count(expr_direction, expr_magnitude, ess_pattern) %>%
  group_by(expr_direction, expr_magnitude) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  ggplot(aes(x = expr_magnitude, y = prop, fill = ess_pattern)) +
  geom_col(position = "stack") +
  facet_wrap(~expr_direction) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c(
    "Higher in XX - Significant"     = "#185FA5",
    "Higher in XX - Not significant" = "#B5D4F4",
    "Higher in XY - Significant"     = "#993C1D",
    "Higher in XY - Not significant" = "#F0997B"
  )) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1)) +
  labs(
    x = "Expression fold-change magnitude",
    y = "Proportion of genes",
    fill = "Essentiality pattern",
    title = "Testis-elevated genes" # Essentiality pattern by expression direction and magnitude
  )


## ECDFs
# --- Step 1: categorize by magnitude AND direction of essentiality fold-change ---
es = df_flip_XXvsXY
es <- es %>%
  mutate(
    ess_direction = ifelse(Ess_FC > 0, "Higher in XX", "Higher in XY"),
    ess_magnitude = case_when(
      Abs_Ess_FC < 0.002 ~ "Small (<0.002)",
      Abs_Ess_FC < 0.005 ~ "Moderate (0.002-0.005)",
      Abs_Ess_FC < 0.01  ~ "Large (0.005-0.01)",
      TRUE               ~ "Extreme (>0.01)"
    ),
    ess_magnitude = factor(ess_magnitude, levels = c(
      "Small (<0.002)", "Moderate (0.002-0.005)", "Large (0.005-0.01)", "Extreme (>0.01)"
    )),
    ess_mag_dir = paste(ess_direction, "-", ess_magnitude)
  )

# --- Step 2: add "All genes" reference category, same trick as before ---
es_all <- es %>%
  mutate(ess_mag_dir = "All genes")

es_combined <- bind_rows(es, es_all) %>%
  mutate(
    ess_mag_dir = factor(ess_mag_dir, levels = c(
      "All genes",
      "Higher in XX - Small (<0.002)",
      "Higher in XX - Moderate (0.002-0.005)",
      "Higher in XX - Large (0.005-0.01)",
      "Higher in XX - Extreme (>0.01)",
      "Higher in XY - Small (<0.002)",
      "Higher in XY - Moderate (0.002-0.005)",
      "Higher in XY - Large (0.005-0.01)",
      "Higher in XY - Extreme (>0.01)"
    ))
  )

# --- Plot: cumulative distribution of Expr_FC by essentiality magnitude x direction ---
all_genes_ecdf <- ggplot(es_combined, aes(x = Expr_FC, color = ess_mag_dir)) +
  stat_ecdf(geom = "step", linewidth = 0.8, alpha = 0.6) +
  scale_color_manual(values = c(
    "All genes" = "grey40",
    "Higher in XX - Small (<0.002)"        = "#B5D4F4",
    "Higher in XX - Moderate (0.002-0.005)"= "#85B7EB",
    "Higher in XX - Large (0.005-0.01)"    = "#378ADD",
    "Higher in XX - Extreme (>0.01)"       = "#0C447C",
    "Higher in XY - Small (<0.002)"        = "#F0997B",
    "Higher in XY - Moderate (0.002-0.005)"= "#D85A30",
    "Higher in XY - Large (0.005-0.01)"    = "#993C1D",
    "Higher in XY - Extreme (>0.01)"       = "#4A1B0C"
  )) +
  theme_classic(base_size = 12) +
  labs(
    x = "Expression fold-change (XX vs XY)",
    y = "Cumulative proportion of genes",
    color = "Essentiality pattern",
    title = "All genes"
  )

# Again for testis elevated genes
es = df_flip_XXvsXY
es <- es[es$Gene %in% testis_elevated_HPA$Gene, ]
es <- es %>%
  mutate(
    ess_direction = ifelse(Ess_FC > 0, "Higher in XX", "Higher in XY"),
    ess_magnitude = case_when(
      Abs_Ess_FC < 0.002 ~ "Small (<0.002)",
      Abs_Ess_FC < 0.005 ~ "Moderate (0.002-0.005)",
      Abs_Ess_FC < 0.01  ~ "Large (0.005-0.01)",
      TRUE               ~ "Extreme (>0.01)"
    ),
    ess_magnitude = factor(ess_magnitude, levels = c(
      "Small (<0.002)", "Moderate (0.002-0.005)", "Large (0.005-0.01)", "Extreme (>0.01)"
    )),
    ess_mag_dir = paste(ess_direction, "-", ess_magnitude)
  )

# --- Step 2: add "All genes" reference category, same trick as before ---
es_all <- es %>%
  mutate(ess_mag_dir = "All genes")

es_combined <- bind_rows(es, es_all) %>%
  mutate(
    ess_mag_dir = factor(ess_mag_dir, levels = c(
      "All genes",
      "Higher in XX - Small (<0.002)",
      "Higher in XX - Moderate (0.002-0.005)",
      "Higher in XX - Large (0.005-0.01)",
      "Higher in XX - Extreme (>0.01)",
      "Higher in XY - Small (<0.002)",
      "Higher in XY - Moderate (0.002-0.005)",
      "Higher in XY - Large (0.005-0.01)",
      "Higher in XY - Extreme (>0.01)"
    ))
  )

# --- Plot: cumulative distribution of Expr_FC by essentiality magnitude x direction ---
testis_genes_ecdf <- ggplot(es_combined, aes(x = Expr_FC, color = ess_mag_dir)) +
  stat_ecdf(geom = "step", linewidth = 0.8, alpha = 0.6) +
  scale_color_manual(values = c(
    "All genes" = "grey40",
    "Higher in XX - Small (<0.002)"        = "#B5D4F4",
    "Higher in XX - Moderate (0.002-0.005)"= "#85B7EB",
    "Higher in XX - Large (0.005-0.01)"    = "#378ADD",
    "Higher in XX - Extreme (>0.01)"       = "#0C447C",
    "Higher in XY - Small (<0.002)"        = "#F0997B",
    "Higher in XY - Moderate (0.002-0.005)"= "#D85A30",
    "Higher in XY - Large (0.005-0.01)"    = "#993C1D",
    "Higher in XY - Extreme (>0.01)"       = "#4A1B0C"
  )) +
  theme_classic(base_size = 12) +
  labs(
    x = "Expression fold-change (XX vs XY)",
    y = "Cumulative proportion of genes",
    color = "Essentiality pattern",
    title = "Testis-elevated genes"
  )


combined <- all_genes_ecdf + testis_genes_ecdf 
ggsave("ECDF.pdf", combined, height = 7, width = 18)
