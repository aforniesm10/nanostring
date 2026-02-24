library(dplyr)
library(ggplot2)
library(tidyverse)
library(readxl)
library(limma)
library(ggforce)
library(ggrepel)
library(reshape2)
library(pheatmap)
library(survival)
library(survminer)

# Subir los datos
results_endo <- read_excel("/media/ibp10685/espacio_simulaci/nanostring/results.xlsx", sheet = 1)
results_hk <- read_excel("/media/ibp10685/espacio_simulaci/nanostring/results.xlsx", sheet = 2)
metadata <- read_excel("/media/ibp10685/espacio_simulaci/nanostring/results.xlsx", sheet = 3)

# Unio metadata i resultats
results_merged <- results_endo %>%
  left_join(metadata, 
            by = c("R_ID" = "mostra seleccionada"))
# Remove samples sense informacio
results_clean <- results_merged %>%
  filter(!is.na(registry_id))

# NHC duplicats ~ mean
results_patient <- results_clean %>%
  group_by(registry_id) %>%
  summarise(
    across(2:57, ~ mean(.x, na.rm = TRUE)),  # media solo de columnas de genes
    .groups = "drop"
  ) %>%
  left_join(
    results_clean %>% select(-2:-57) %>% distinct(registry_id, .keep_all = TRUE),
    by = "registry_id")
results_patient$rfs <- factor(results_patient$rfs, levels = c(0,1))

# Expression matrix
expr_matrix <- as.matrix(results_patient[, 2:57])
rownames(expr_matrix) <- results_patient$registry_id
expr_matrix <- t(expr_matrix)

######################## PCA #################################
pca_res <- prcomp(t(expr_matrix), scale. = T)

pca_df <- data.frame(
  Sample = as.factor(colnames(expr_matrix)),
  PC1 = pca_res$x[,1],
  PC2 = pca_res$x[,2],
  rfs = factor(results_patient$rfs))

ggplot(pca_df, aes(x = PC1, y = PC2, color = rfs, label = Sample)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_text_repel(size = 3) +
  stat_ellipse(type = "norm", level = 0.95, alpha = 0.2, aes(fill = rfs), geom = "polygon") +
  labs(title = "PCA de genes con elipse por RFS", x = "PC1", y = "PC2", color = "RFS", fill = "RFS") +
  theme_minimal() +
  theme(legend.position = "top")

################# Limma analysis - Rfs 1 vs 0 #####################
# Design
design <- model.matrix(~ rfs, data = results_patient)

# Estadística
fit <- lmFit(expr_matrix, design)
fit <- eBayes(fit)

# Results
results_deg <- topTable(fit, coef = "rfs1", number = Inf, adjust.method = "BH")

################## Correlation analysis ###########################
# Correlación genes x genes (Spearman)
gene_cor <- cor(t(expr_matrix), method = "spearman")  

# Heatmap de correlaciones entre genes
pheatmap(gene_cor,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         display_numbers = FALSE,
         na_col = "white", 
         color = colorRampPalette(c("blue", "white", "red"))(50),
         main = "Correlación entre genes")

# Variable clíniques
results_patient_clean <- results_patient[!is.na(results_patient$mitotic_index), ]
expr_matrix_clean <- expr_matrix[, colnames(expr_matrix) %in% results_patient_clean$registry_id]

# Seleccionar variables clínicas continuas
clinical_vars <- results_patient_clean %>%
  select(breslow, mitotic_index)

# Correlación genes x variables clínicas
# Correlacio
gene_clin_cor <- sapply(1:nrow(expr_matrix_clean), function(i){
  sapply(clinical_vars, function(clin_var){
    cor(expr_matrix_clean[i, ], clin_var, method = "spearman")})})
gene_clin_cor <- as.data.frame(t(gene_clin_cor))
rownames(gene_clin_cor) <- rownames(expr_matrix_clean)  
colnames(gene_clin_cor) <- colnames(clinical_vars)  

# P-value
gene_clin_p <- sapply(1:nrow(expr_matrix_clean), function(i){
  sapply(clinical_vars, function(clin_var){
    cor.test(expr_matrix_clean[i, ], clin_var, method = "spearman")$p.value})})
gene_clin_p <- as.data.frame(t(gene_clin_p))
rownames(gene_clin_p) <- rownames(expr_matrix_clean)
colnames(gene_clin_p) <- colnames(clinical_vars)
gene_clin_p$Padj_breslow <- p.adjust(gene_clin_p$breslow, method = "BH")
gene_clin_p$Padj_mitotic_index <- p.adjust(gene_clin_p$mitotic_index, method = "BH")

# Top 3 genes con mayor correlación absoluta con breslow
top_genes_breslow <- rownames(gene_clin_cor)[order(abs(gene_clin_cor$breslow), decreasing = TRUE)][1:3]

for(g in top_genes_breslow){
  ggplot(results_patient_clean, aes(x = get(g), y = breslow)) +
    geom_point(color = "darkred") +
    geom_smooth(method = "lm", se = TRUE, color = "red") +
    labs(title = paste("Breslow vs", g), x = g, y = "Breslow") +
    theme_minimal() -> p
  print(p)
}

# Para breslow
signif_genes_breslow <- rownames(gene_clin_p)[gene_clin_p$Padj_breslow < 0.05]

# Para mitotic_index
signif_genes_mitotic <- rownames(gene_clin_p)[gene_clin_p$Padj_mitotic_index < 0.05]

length(signif_genes_breslow)   # cuántos genes significativos para breslow
length(signif_genes_mitotic)   # cuántos genes significativos para mitotic_index

# Top 3 breslow
top_genes_breslow <- signif_genes_breslow[order(abs(gene_clin_cor[signif_genes_breslow, "breslow"]), decreasing = TRUE)][1:3]

for(g in top_genes_breslow){
  ggplot(results_patient_clean, aes(x = get(g), y = breslow)) +
    geom_point(color = "darkred") +
    geom_smooth(method = "lm", se = TRUE, color = "red") +
    labs(title = paste("Breslow vs", g), x = g, y = "Breslow") +
    theme_minimal() -> p
  print(p)}

# Top 3 mitotic_index
top_genes_mitotic <- signif_genes_mitotic[order(abs(gene_clin_cor[signif_genes_mitotic, "mitotic_index"]), decreasing = TRUE)][1:3]

for(g in top_genes_mitotic){
  ggplot(results_patient_clean, aes(x = get(g), y = mitotic_index)) +
    geom_point(color = "darkblue") +
    geom_smooth(method = "lm", se = TRUE, color = "blue") +
    labs(title = paste("Mitotic Index vs", g), x = g, y = "Mitotic Index") +
    theme_minimal() -> p
  print(p)}

###################### Survival Analysis #############################
# Crear data frame con variables de supervivencia
surv_data <- as.data.frame(results_patient[, c("rfs", "years_rfs")])
rownames(surv_data) <- results_patient$registry_id

# AURKA 37
# AXL 144

gene_of_interest <- "AXL"

# Categorizar según mediana de expresión
t <- 144
surv_data$expr_group <- ifelse(results_patient[[gene_of_interest]] < t, "Low", "High")

surv_data$expr_group <- factor(surv_data$expr_group, levels = c("Low", "High"))

# Asegurar que el evento sea numérico 0/1
surv_data$rfs <- as.numeric(surv_data$rfs)

# Crear objeto Surv
surv_obj <- Surv(time = surv_data$years_rfs, event = surv_data$rfs)

# Ajuste Kaplan-Meier
fit_km <- survfit(surv_obj ~ expr_group, data = surv_data)

# Graficar
ggsurvplot(fit_km, data = surv_data,
           pval = TRUE,
           risk.table = TRUE,
           title = paste("RFS según expresión de", gene_of_interest),
           legend.labs = c("Low", "High"),
           palette = c("steelblue", "firebrick"))

