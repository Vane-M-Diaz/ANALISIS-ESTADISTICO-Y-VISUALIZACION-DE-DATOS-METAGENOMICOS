# Script completo en R para análisis de diversidad microbiana
# Nivel taxonómico: género

# Cargar librerías
library(vegan)
library(ggplot2)
library(readr)
library(readxl)
library(data.table)
library(dplyr)
library(ggpubr)
library(reshape2)
library(RColorBrewer)
library(openxlsx)

# Cargar tabla de abundancia
archivo <- "C:/Users/labneurofisiologia/Desktop/Vane_coassembly/results/tables/Vane_coassembly.genus.allfilter.abund.tsv"
dataset <- read_delim(archivo, delim = "\t")
dataset[is.na(dataset)] <- 0

dataset_df <- as.data.frame(dataset)
rownames(dataset_df) <- dataset_df[[1]]
dataset_df <- dataset_df[, -1]
dataset_df <- dataset_df[!grepl("^k_Viruses|^k_Eukaryota", rownames(dataset_df)), ]
rownames(dataset_df) <- sub(".*g_", "", rownames(dataset_df))

# Normalización
normalizar_abundancia <- function(df) {
  df_num <- df[, sapply(df, is.numeric)]
  df_norm <- sweep(df_num, 2, colSums(df_num), "/")
  return(df_norm)
}

df_t <- t(dataset_df)
df_filtrado <- df_t[, colSums(df_t) > 10]
df_t2 <- as.data.frame(df_filtrado[, colSums(df_filtrado != 0) > 6])

# Correlaciones extremas
cor_spearman <- cor(df_t2, method = "spearman")
idx <- which((cor_spearman > 0.99 | cor_spearman < -0.99) & upper.tri(cor_spearman), arr.ind = TRUE)
cor_extremas <- data.frame(
  Variable1 = rownames(cor_spearman)[idx[, 1]],
  Variable2 = colnames(cor_spearman)[idx[, 2]],
  Correlacion = cor_spearman[idx]
)

# Metadatos
metadatos <- read_excel("C:/Users/labneurofisiologia/Desktop/R/BASE_DATOS_TEA_NT_all.xlsx")
df_t2 <- cbind(df_t2, metadatos[, c("GRUPO", "TGIF", "UNIFICADO")])
df_t2 <- df_t2[, c((ncol(df_t2)-2):ncol(df_t2), 1:(ncol(df_t2)-3))]

# Normalizar abundancia
abund_rel <- normalizar_abundancia(df_t2)

# Diversidad alfa
shannon <- diversity(abund_rel, index = "shannon")
simpson <- diversity(abund_rel, index = "simpson")
richness <- specnumber(abund_rel)  # número de OTUs diferentes por muestra
alpha_div <- data.frame(
  Sample = rownames(abund_rel),
  Shannon = shannon,
  Simpson = simpson,
  Richness = richness,
  GRUPO = df_t2$GRUPO,
  TGIF = df_t2$TGIF,
  UNIFICADO = df_t2$UNIFICADO
)
write.table(alpha_div, "diversidad_alfa_Genero.tsv", sep = "\t", row.names = FALSE)

# Graficar diversidad alfa (SHANNON) (boxplot + jitter + prueba estadística manual)

# GRUPO
png("diversidad_alfa_Shannon_grupo_G.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = GRUPO, y = Shannon, fill = GRUPO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Shannon) por GRUPO", y = "Índice de Shannon", x = "Grupo")
dev.off()

# TGIF
png("diversidad_alfa_Shannon_tgif_G.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = TGIF, y = Shannon, fill = TGIF)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Shannon) por TGIF", y = "Índice de Shannon", x = "TGIF")
dev.off()

# UNIFICADO
png("diversidad_alfa_Shannon_unificado_G.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = UNIFICADO, y = Shannon, fill = UNIFICADO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Shannon) por UNIFICADO", y = "Índice de Shannon", x = "Unificado")
dev.off()

# UNIFICADO - Diversidad Alfa (Shannon)
png("diversidad_alfa_Shannon2_unificado_G.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = UNIFICADO, y = Shannon, fill = UNIFICADO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "kruskal.test", label = "p.format", label.y = max(alpha_div$Shannon, na.rm = TRUE) * 1.0) +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Shannon) por UNIFICADO", y = "Índice de Shannon", x = "Unificado")
dev.off()

# Graficar diversidad alfa (SIMPSON)

# GRUPO
png("diversidad_alfa_Simpson_grupo_G.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = GRUPO, y = Simpson, fill = GRUPO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Simpson) por GRUPO", y = "Índice de Simpson", x = "Grupo")
dev.off()

# TGIF
png("diversidad_alfa_Simpson_tgif_G.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = TGIF, y = Simpson, fill = TGIF)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Simpson) por TGIF", y = "Índice de Simpson", x = "TGIF")
dev.off()

# UNIFICADO
png("diversidad_alfa_Simpson_unificado_G.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = UNIFICADO, y = Simpson, fill = UNIFICADO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Simpson) por UNIFICADO", y = "Índice de Simpson", x = "Unificado")
dev.off()

# UNIFICADO - Diversidad Alfa (Simpson)
png("diversidad_alfa_Simpson2_unificado_G.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = UNIFICADO, y = Simpson, fill = UNIFICADO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "kruskal.test", label = "p.format", label.y = max(alpha_div$Simpson, na.rm = TRUE) * 1.0) +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Simpson) por UNIFICADO", y = "Índice de Simpson", x = "Unificado")
dev.off()

# Graficar diversidad alfa (RICHNESS) 

# GRUPO
png("diversidad_alfa_Richness_grupo_G.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = GRUPO, y = Richness, fill = GRUPO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Richness) por GRUPO", y = "Índice de Richness", x = "Grupo")
dev.off()

# TGIF
png("diversidad_alfa_Richness_tgif_G.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = TGIF, y = Richness, fill = TGIF)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Richness) por TGIF", y = "Índice de Richness", x = "TGIF")
dev.off()

# UNIFICADO
png("diversidad_alfa_Richness_unificado_G.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = UNIFICADO, y = Richness, fill = UNIFICADO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Richness) por UNIFICADO", y = "Índice de Richness", x = "Unificado")
dev.off()

# UNIFICADO - Diversidad Alfa (Richness)
png("diversidad_alfa_Richness2_unificado_G.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = UNIFICADO, y = Richness, fill = UNIFICADO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "kruskal.test", label = "p.format", label.y = max(alpha_div$Richness, na.rm = TRUE) * 1.1) +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Richness) por UNIFICADO", y = "Índice de Richness", x = "Unificado")
dev.off()

sum(is.na(abund_rel))


# Rarefacción
colores <- ifelse(alpha_div$GRUPO == "TEA", "#1f77b4", "#ff7f0e")
png("rarefaccion_por_grupo.png", 900, 600)
rarecurve(df_t, step = 100, col = colores, label = FALSE, cex = 0.6, 
          ylab = "Taxones observados", xlab = "Lecturas muestreadas", main = "Curva de rarefacción por grupo")
legend("bottomright", legend = levels(as.factor(alpha_div$GRUPO)), fill = unique(colores))
dev.off()

# STACKED BAR PLOT

df_abund <- as.data.frame(abund_rel)
df_abund$Sample <- rownames(df_abund)
df_abund_long <- reshape2::melt(df_abund, id.vars = "Sample", variable.name = "Genero", value.name = "Abundancia")

png("stacked_barplot_genus.png", 1600, 800)
ggplot(df_abund_long, aes(x = Sample, y = Abundancia, fill = Genero)) +
  geom_bar(stat = "identity") +
  labs(title = "Composición por género microbiano", x = "Muestra", y = "Abundancia relativa") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  scale_fill_manual(values = colorRampPalette(brewer.pal(8, "Set3"))(length(unique(df_abund_long$Genero))))
dev.off()

# Top 20 géneros

total_abund <- colSums(abund_rel)
top_generos <- names(sort(total_abund, decreasing = TRUE)[1:20])
df_abund_top <- abund_rel[, top_generos]
df_abund_top$Otros <- rowSums(abund_rel[, !(colnames(abund_rel) %in% top_generos)])

df_abund_top$Sample <- rownames(df_abund_top)
df_abund_long <- reshape2::melt(df_abund_top, id.vars = "Sample", variable.name = "Genero", value.name = "Abundancia")

png("stacked_barplot_top20_G.png", 1600, 800)
ggplot(df_abund_long, aes(x = Sample, y = Abundancia, fill = Genero)) +
  geom_bar(stat = "identity") +
  labs(title = "Composición por género microbiano (Top 20)", x = "Muestra", y = "Abundancia relativa") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  guides(fill = guide_legend(ncol = 4)) +
  scale_fill_manual(values = colorRampPalette(brewer.pal(8, "Set3"))(length(unique(df_abund_long$Genero))))
dev.off()

# Top 20 géneros más abundantes
total_abund <- colSums(abund_rel)
top_generos <- names(sort(total_abund, decreasing = TRUE)[1:20])

# Filtrar solo los géneros top 20
df_abund_top <- abund_rel[, top_generos]
df_abund_top$Sample <- rownames(df_abund_top)

# Convertir a formato largo para ggplot2
df_abund_long <- reshape2::melt(df_abund_top, id.vars = "Sample", variable.name = "Genero", value.name = "Abundancia")

# Graficar stacked bar plot sin "Otros"
png("stacked_barplot_top20_only_G.png", width = 1600, height = 800)
ggplot(df_abund_long, aes(x = Sample, y = Abundancia, fill = Genero)) +
  geom_bar(stat = "identity") +
  labs(
    title = "Composición por género microbiano (Top 20)",
    x = "Muestra", y = "Abundancia relativa"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  guides(fill = guide_legend(ncol = 4)) +
  scale_fill_manual(values = colorRampPalette(brewer.pal(8, "Set3"))(length(unique(df_abund_long$Genero))))
dev.off()

# Top 10 géneros más abundantes
total_abund <- colSums(abund_rel)
top_generos <- names(sort(total_abund, decreasing = TRUE)[1:10])

# Filtrar solo los géneros top 10
df_abund_top <- abund_rel[, top_generos]
df_abund_top$Sample <- rownames(df_abund_top)

# Convertir a formato largo para ggplot2
df_abund_long <- reshape2::melt(df_abund_top, id.vars = "Sample", variable.name = "Genero", value.name = "Abundancia")

# Graficar stacked bar plot solo con top 10
png("stacked_barplot_top10_G.png", width = 1400, height = 700)
ggplot(df_abund_long, aes(x = Sample, y = Abundancia, fill = Genero)) +
  geom_bar(stat = "identity") +
  labs(
    title = "Composición por género microbiano (Top 10)",
    x = "Muestra", y = "Abundancia relativa"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  guides(fill = guide_legend(ncol = 2)) +
  scale_fill_manual(values = colorRampPalette(brewer.pal(8, "Set3"))(length(unique(df_abund_long$Genero))))
dev.off()

# Diversidad beta y PCoA
bray_dist <- vegdist(abund_rel, method = "bray")
pcoa_result <- cmdscale(bray_dist, eig = TRUE, k = 2)
pcoa_df <- data.frame(
  Sample = rownames(pcoa_result$points),
  PC1 = pcoa_result$points[,1],
  PC2 = pcoa_result$points[,2],
  GRUPO = alpha_div$GRUPO,
  TGIF = alpha_div$TGIF,
  UNIFICADO = alpha_div$UNIFICADO
)

# Visualizar PCoA coloreando por GRUPO, TGIF y UNIFICADO

# PCoA por GRUPO
png("pcoa_grupos_G.png", width = 800, height = 600)
ggplot(pcoa_df, aes(x = PC1, y = PC2, color = GRUPO)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(type = "norm", linetype = 2) +
  labs(title = "PCoA - Bray-Curtis por GRUPO", x = "PCoA 1", y = "PCoA 2") +
  theme_minimal()
dev.off()

# PCoA por TGIF
png("pcoa_TGIF_G.png", width = 800, height = 600)
ggplot(pcoa_df, aes(x = PC1, y = PC2, color = TGIF)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(type = "norm", linetype = 2) +
  labs(title = "PCoA - Bray-Curtis por TGIF", x = "PCoA 1", y = "PCoA 2") +
  theme_minimal()
dev.off()

# PCoA por UNIFICADO
png("pcoa_Unificado_G.png", width = 800, height = 600)
ggplot(pcoa_df, aes(x = PC1, y = PC2, color = UNIFICADO)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(type = "norm", linetype = 2) +
  labs(title = "PCoA - Bray-Curtis por UNIFICADO", x = "PCoA 1", y = "PCoA 2") +
  theme_minimal()
dev.off()


# PERMANOVA
adonis_results <- list()
for (var in c("GRUPO", "TGIF", "UNIFICADO")) {
  adonis_results[[var]] <- adonis2(bray_dist ~ alpha_div[[var]])
}

# Guardar resultados estadísticos
wilcox_p_values <- sapply(c("GRUPO", "TGIF"), function(var) {
  formula <- as.formula(paste("Shannon ~", var))
  test <- wilcox.test(formula, data = alpha_div)
  return(test$p.value)
})
write.table(wilcox_p_values, "wilcoxon_shannon_pvalues.tsv", sep = "\t")

adonis_df <- do.call(rbind, lapply(names(adonis_results), function(var) {
  res <- adonis_results[[var]]
  data.frame(Variable = var,
             Df = res$Df[1],
             R2 = res$R2[1],
             F = res$F[1],
             P_value = res$`Pr(>F)`[1])
}))
write.table(adonis_df, "permanova_results.tsv", sep = "\t", row.names = FALSE)

wb <- createWorkbook()
addWorksheet(wb, "Wilcoxon")
writeData(wb, "Wilcoxon", as.data.frame(wilcox_p_values))
addWorksheet(wb, "PERMANOVA")
writeData(wb, "PERMANOVA", adonis_df)
saveWorkbook(wb, "resultados_estadisticos.xlsx", overwrite = TRUE)

cat("Análisis completo realizado correctamente.\n")


library(vegan)
