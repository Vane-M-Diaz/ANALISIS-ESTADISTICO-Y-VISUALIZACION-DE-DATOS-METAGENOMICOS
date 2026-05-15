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
library(rstatix)


install.packages("coin")


dataset <- read_delim("C:/Users/labneurofisiologia/Desktop/Vane_coassembly/results/tables/Vane_coassembly.family.allfilter.abund.tsv", delim = "\t")

dataset[is.na(dataset)] <- 0  # Reemplazar NA por ceros

# Convertir a data.frame base (no tibble)
dataset_df <- as.data.frame(dataset)

# Usar la primera columna como rownames y eliminarla del cuerpo
rownames(dataset_df) <- dataset_df[[1]]
dataset_df <- dataset_df[, -1]

# Filtrar las filas cuyos rownames NO empiecen con "k_Viruses" o "k_Eukaryota"
dataset_df <- dataset_df[!grepl("^k_Viruses|^k_Eukaryota", rownames(dataset_df)), ]

# Extraer solo el nombre después de "f_"
rownames(dataset_df) <- sub(".*f_", "", rownames(dataset_df))



normalizar_abundancia <- function(df) {
  df_num <- df[, sapply(df, is.numeric)] # Separar solo las columnas numéricas
  df_norm <- sweep(df_num, 2, colSums(df_num), "/") # Normalizar (por columnas): abundancia relativa
return(df_norm)
}

df_t <- t(dataset_df)  # Transponer: muestras x features

df_filtrado <- df_t[, colSums(df_t) > 10] # Filtrar columnas cuya suma total sea mayor a 10

df_t2 <- as.data.frame(df_filtrado[, colSums(df_filtrado != 0) > 6]) #Filtrar columnas de solo ceros


# Calcular matriz de correlación de Spearman
cor_spearman <- cor(df_t2, method = "spearman")

# Obtener pares con correlación > 0.99 o < -0.99 (sin duplicados)
idx <- which((cor_spearman > 0.99 | cor_spearman < -0.99) & upper.tri(cor_spearman), arr.ind = TRUE)

# Crear un data.frame con los resultados
cor_extremas <- data.frame(
  Variable1 = rownames(cor_spearman)[idx[, 1]],
  Variable2 = colnames(cor_spearman)[idx[, 2]],
  Correlacion = cor_spearman[idx]
)

print(cor_extremas)

write.table(cor_extremas, "Cor_Spearman_Familia.tsv", sep = "\t", row.names = FALSE)

# Añadir Columnas de METADATOS a df_t2
metadatos <- read_excel("C:/Users/labneurofisiologia/Desktop/R/BASE_DATOS_TEA_NT_all.xlsx")
names(metadatos)

df_t2 <- cbind(df_t2, metadatos[, c("GRUPO", "TGIF", "UNIFICADO")])
df_t2[,(ncol(df_t2)-4):(ncol(df_t2))] #mirar las ultimas columnas del archivo df_t2

# Reorganizar columnas: mover las 3 últimas al principio
df_t2 <- df_t2[, c((ncol(df_t2)-2):ncol(df_t2), 1:(ncol(df_t2)-3))]


# Normalización
abund_rel <- normalizar_abundancia(df_t2)




# =========================================================
# DIVERSIDAD ALFA + ESTADÍSTICA ROBUSTA
# =========================================================

# Normalización
abund_rel <- normalizar_abundancia(df_t2)

# Índices de diversidad alfa
shannon  <- diversity(abund_rel, index = "shannon")
simpson  <- diversity(abund_rel, index = "simpson")
richness <- specnumber(abund_rel)

alpha_div <- data.frame(
  Sample     = rownames(abund_rel),
  Shannon    = shannon,
  Simpson    = simpson,
  Richness   = richness,
  GRUPO      = df_t2$GRUPO,
  TGIF       = df_t2$TGIF,
  UNIFICADO  = df_t2$UNIFICADO
)

write.table(alpha_div,
            "diversidad_alfa_Familia.tsv",
            sep = "\t",
            row.names = FALSE)

# =========================================================
# FUNCIÓN PARA CALCULAR:
# - WILCOXON / KRUSKAL
# - FDR (Benjamini-Hochberg)
# - TAMAÑO DEL EFECTO
# =========================================================

analisis_alpha <- function(data, indice, variable){
  
  formula_txt <- paste(indice, "~", variable)
  formula_obj <- as.formula(formula_txt)
  
  n_grupos <- length(unique(data[[variable]]))
  
  # ------------------------------------------
  # DOS GRUPOS -> WILCOXON + RANK BISERIAL
  # ------------------------------------------
  
  if(n_grupos == 2){
    
    prueba <- wilcox.test(formula_obj, data = data)
    
    efecto <- wilcox_effsize(
      data,
      formula_obj
    )
    
    resultado <- data.frame(
      Variable = variable,
      Indice = indice,
      Test = "Wilcoxon",
      Estadistico = prueba$statistic,
      P_value = prueba$p.value,
      Effect_size = efecto$effsize,
      Magnitud = efecto$magnitude
    )
    
  } else {
    
    # ------------------------------------------
    # MÁS DE DOS GRUPOS -> KRUSKAL
    # ------------------------------------------
    
    prueba <- kruskal.test(formula_obj, data = data)
    
    efecto <- kruskal_effsize(
      data,
      formula_obj
    )
    
    resultado <- data.frame(
      Variable = variable,
      Indice = indice,
      Test = "Kruskal-Wallis",
      Estadistico = prueba$statistic,
      P_value = prueba$p.value,
      Effect_size = efecto$effsize,
      Magnitud = efecto$magnitude
    )
  }
  
  return(resultado)
}

# =========================================================
# EJECUTAR TODOS LOS ANÁLISIS
# =========================================================

indices <- c("Shannon", "Simpson", "Richness")
variables <- c("GRUPO", "TGIF", "UNIFICADO")

resultados_alpha <- do.call(
  rbind,
  lapply(indices, function(ind){
    
    do.call(
      rbind,
      lapply(variables, function(var){
        
        analisis_alpha(alpha_div, ind, var)
        
      })
    )
  })
)

# =========================================================
# CORRECCIÓN FDR
# =========================================================

resultados_alpha$FDR_BH <- p.adjust(
  resultados_alpha$P_value,
  method = "BH"
)

# =========================================================
# INTERPRETACIÓN DE SIGNIFICANCIA
# =========================================================

resultados_alpha$Significativo <- ifelse(
  resultados_alpha$FDR_BH < 0.05,
  "Sí",
  "No"
)

# =========================================================
# GUARDAR RESULTADOS
# =========================================================

write.table(
  resultados_alpha,
  "Diversidad_Alfa_Estadistica.tsv",
  sep = "\t",
  row.names = FALSE
)

# Excel
wb <- createWorkbook()

addWorksheet(wb, "Alpha_diversity")
writeData(wb, "Alpha_diversity", alpha_div)

addWorksheet(wb, "Estadistica_alpha")
writeData(wb, "Estadistica_alpha", resultados_alpha)

saveWorkbook(
  wb,
  "Resultados_Diversidad_Alfa.xlsx",
  overwrite = TRUE
)

print(resultados_alpha)



# Diversidad alfa (Shannon y Simpson)
shannon <- diversity(abund_rel, index = "shannon")
simpson <- diversity(abund_rel, index = "simpson")
richness <- specnumber(abund_rel)  # número de OTUs diferentes por muestra

alpha_div <- data.frame(
  Sample  = rownames(abund_rel),
  Shannon = shannon,
  Simpson = simpson,
  Richness = richness,
  GRUPO   = df_t2$GRUPO,
  TGIF    = df_t2$TGIF,
  UNIFICADO = df_t2$UNIFICADO
)

write.table(alpha_div, "diversidad_alfa_Familia.tsv", sep = "\t", row.names = FALSE)


# Graficar diversidad alfa (SHANNON) (boxplot + jitter + prueba estadística manual)

# GRUPO
png("diversidad_alfa_Shannon_grupo_F.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = GRUPO, y = Shannon, fill = GRUPO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Shannon) por GRUPO", y = "Índice de Shannon", x = "Grupo")
dev.off()

# TGIF
png("diversidad_alfa_Shannon_tgif_F.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = TGIF, y = Shannon, fill = TGIF)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Shannon) por TGIF", y = "Índice de Shannon", x = "TGIF")
dev.off()

# UNIFICADO
png("diversidad_alfa_Shannon_unificado_F.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = UNIFICADO, y = Shannon, fill = UNIFICADO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Shannon) por UNIFICADO", y = "Índice de Shannon", x = "Unificado")
dev.off()

# UNIFICADO - Diversidad Alfa (Shannon)
png("diversidad_alfa_Shannon2_unificado_F.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = UNIFICADO, y = Shannon, fill = UNIFICADO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "kruskal.test", label = "p.format", label.y = max(alpha_div$Shannon, na.rm = TRUE) * 1.0) +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Shannon) por UNIFICADO", y = "Índice de Shannon", x = "Unificado")
dev.off()



# Graficar diversidad alfa (SIMPSON)

# GRUPO
png("diversidad_alfa_Simpson_grupo_F.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = GRUPO, y = Simpson, fill = GRUPO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Simpson) por GRUPO", y = "Índice de Simpson", x = "Grupo")
dev.off()

# TGIF
png("diversidad_alfa_Simpson_tgif_F.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = TGIF, y = Simpson, fill = TGIF)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Simpson) por TGIF", y = "Índice de Simpson", x = "TGIF")
dev.off()

# UNIFICADO
png("diversidad_alfa_Simpson_unificado_F.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = UNIFICADO, y = Simpson, fill = UNIFICADO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Simpson) por UNIFICADO", y = "Índice de Simpson", x = "Unificado")
dev.off()

# UNIFICADO - Diversidad Alfa (Simpson)
png("diversidad_alfa_Simpson2_unificado_F.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = UNIFICADO, y = Simpson, fill = UNIFICADO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "kruskal.test", label = "p.format", label.y = max(alpha_div$Simpson, na.rm = TRUE) * 1.0) +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Simpson) por UNIFICADO", y = "Índice de Simpson", x = "Unificado")
dev.off()

# Graficar diversidad alfa (RICHNESS) (boxplot + jitter + prueba estadística manual)

# GRUPO
png("diversidad_alfa_Richness_grupo_F.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = GRUPO, y = Richness, fill = GRUPO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Richness) por GRUPO", y = "Índice de Richness", x = "Grupo")
dev.off()

# TGIF
png("diversidad_alfa_Richness_tgif_F.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = TGIF, y = Richness, fill = TGIF)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Richness) por TGIF", y = "Índice de Richness", x = "TGIF")
dev.off()

# UNIFICADO
png("diversidad_alfa_Richness_unificado_F.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = UNIFICADO, y = Richness, fill = UNIFICADO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test") +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Richness) por UNIFICADO", y = "Índice de Richness", x = "Unificado")
dev.off()

# UNIFICADO - Diversidad Alfa (Richness)
png("diversidad_alfa_Richness2_unificado_F.png", width = 800, height = 600)
ggplot(alpha_div, aes(x = UNIFICADO, y = Richness, fill = UNIFICADO)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "kruskal.test", label = "p.format", label.y = max(alpha_div$Richness, na.rm = TRUE) * 1.0) +
  theme_minimal() +
  labs(title = "Diversidad Alfa (Richness) por UNIFICADO", y = "Índice de Richness", x = "Unificado")
dev.off()


sum(is.na(abund_rel))


# Agregar prueba estadística (Wilcoxon) sin ggpubr

#wilcox_p <- wilcox.test(Shannon ~ df_t2.Grupo, data = alpha_div)$p.va

# Lista de variables categóricas
variables <- c("GRUPO", "TGIF") #UNIFICADO no se puede por que tiene mas de 2 categorias

# Calcular p-valores para cada variable con relación a Shannon
wilcox_p_values <- sapply(variables, function(var) {
  formula <- as.formula(paste("Shannon ~", var))
  test <- wilcox.test(formula, data = alpha_div)
  return(test$p.value)
})

# Ver resultados
print(wilcox_p_values)


# RAREFACCIÓN

# Verifica alineación de nombres
all(rownames(df_t) == alpha_div$Sample)  # debe ser TRUE

# Crear un vector de colores por grupo
grupos <- as.factor(alpha_div$GRUPO)
colores <- ifelse(grupos == "TEA", "#1f77b4", "#ff7f0e")  # azul para TEA, naranja para NT

# Graficar rarefacción con colores
png("rarefaccion_por_grupo.png", width = 900, height = 600)
rarecurve(df_t, step = 100, col = colores, label = FALSE, cex = 0.6, 
          ylab = "Taxones observados", xlab = "Lecturas muestreadas", main = "Curva de rarefacción por grupo")
legend("bottomright", legend = levels(grupos), fill = c("#1f77b4", "#ff7f0e"))
dev.off()


# Rarefacción (usando abundancia absoluta)
png("rarefaccion.png", width = 800, height = 600)
rarecurve(df_t, step = 100, cex = 0.6)
dev.off()

# STACKED BAR PLOT

# Stacked bar plot
df_abund <- as.data.frame(abund_rel)
df_abund$Sample <- rownames(df_abund)
df_abund_long <- reshape2::melt(df_abund, id.vars = "Sample", variable.name = "Familia", value.name = "Abundancia")

png("stacked_barplot_family.png", 1600, 800)
ggplot(df_abund_long, aes(x = Sample, y = Abundancia, fill = Familia)) +
  geom_bar(stat = "identity") +
  labs(title = "Composición por familia microbiana", x = "Muestra", y = "Abundancia relativa") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  scale_fill_manual(values = colorRampPalette(brewer.pal(8, "Set3"))(length(unique(df_abund_long$Familia))))
dev.off()

# Top 20 familias

total_abund <- colSums(abund_rel)
top_familias <- names(sort(total_abund, decreasing = TRUE)[1:20])
df_abund_top <- abund_rel[, top_familias]
df_abund_top$Otros <- rowSums(abund_rel[, !(colnames(abund_rel) %in% top_familias)])

df_abund_top$Sample <- rownames(df_abund_top)
df_abund_long <- reshape2::melt(df_abund_top, id.vars = "Sample", variable.name = "Familia", value.name = "Abundancia")

png("stacked_barplot_top20_F.png", 1600, 800)
ggplot(df_abund_long, aes(x = Sample, y = Abundancia, fill = Familia)) +
  geom_bar(stat = "identity") +
  labs(title = "Composición por familia microbiana (Top 20)", x = "Muestra", y = "Abundancia relativa") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  guides(fill = guide_legend(ncol = 4)) +
  scale_fill_manual(values = colorRampPalette(brewer.pal(8, "Set3"))(length(unique(df_abund_long$Familia))))
dev.off()

# Top 20 familias más abundantes
total_abund <- colSums(abund_rel)
top_familias <- names(sort(total_abund, decreasing = TRUE)[1:20])

# Filtrar solo las familias top 20
df_abund_top <- abund_rel[, top_familias]
df_abund_top$Sample <- rownames(df_abund_top)

# Convertir a formato largo para ggplot2
df_abund_long <- reshape2::melt(df_abund_top, id.vars = "Sample", variable.name = "Familia", value.name = "Abundancia")

# Graficar stacked bar plot sin "Otros"
png("stacked_barplot_top20_only_F.png", width = 1600, height = 800)
ggplot(df_abund_long, aes(x = Sample, y = Abundancia, fill = Familia)) +
  geom_bar(stat = "identity") +
  labs(
    title = "Composición por familia microbiana (Top 20)",
    x = "Muestra", y = "Abundancia relativa"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  guides(fill = guide_legend(ncol = 4)) +
  scale_fill_manual(values = colorRampPalette(brewer.pal(8, "Set3"))(length(unique(df_abund_long$Familia))))
dev.off()

# Top 10 familias más abundantes
total_abund <- colSums(abund_rel)
top_familias <- names(sort(total_abund, decreasing = TRUE)[1:10])

# Filtrar solo las familias top 10
df_abund_top <- abund_rel[, top_familias]
df_abund_top$Sample <- rownames(df_abund_top)

# Convertir a formato largo para ggplot2
df_abund_long <- reshape2::melt(df_abund_top, id.vars = "Sample", variable.name = "Familia", value.name = "Abundancia")

# Graficar stacked bar plot solo con top 10
png("stacked_barplot_top10_F.png", width = 1400, height = 700)
ggplot(df_abund_long, aes(x = Sample, y = Abundancia, fill = Familia)) +
  geom_bar(stat = "identity") +
  labs(
    title = "Composición por familia microbiana (Top 10)",
    x = "Muestra", y = "Abundancia relativa"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  guides(fill = guide_legend(ncol = 2)) +
  scale_fill_manual(values = colorRampPalette(brewer.pal(8, "Set3"))(length(unique(df_abund_long$Familia))))
dev.off()

# Diversidad beta (Bray-Curtis)

bray_dist <- vegdist(abund_rel, method = "bray")

# PCoA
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
png("pcoa_grupos_F.png", width = 800, height = 600)
ggplot(pcoa_df, aes(x = PC1, y = PC2, color = GRUPO)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(type = "norm", linetype = 2) +
  labs(title = "PCoA - Bray-Curtis por GRUPO", x = "PCoA 1", y = "PCoA 2") +
  theme_minimal()
dev.off()

# PCoA por TGIF
png("pcoa_TGIF_F.png", width = 800, height = 600)
ggplot(pcoa_df, aes(x = PC1, y = PC2, color = TGIF)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(type = "norm", linetype = 2) +
  labs(title = "PCoA - Bray-Curtis por TGIF", x = "PCoA 1", y = "PCoA 2") +
  theme_minimal()
dev.off()

# PCoA por UNIFICADO
png("pcoa_Unificado_F.png", width = 800, height = 600)
ggplot(pcoa_df, aes(x = PC1, y = PC2, color = UNIFICADO)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(type = "norm", linetype = 2) +
  labs(title = "PCoA - Bray-Curtis por UNIFICADO", x = "PCoA 1", y = "PCoA 2") +
  theme_minimal()
dev.off()


# Prueba estadística en diversidad beta (PERMANOVA)

# PERMANOVA
adonis_results <- list()
for (var in c("GRUPO", "TGIF", "UNIFICADO")) {
  adonis_results[[var]] <- adonis2(bray_dist ~ alpha_div[[var]])
}

# Ver resultados
adonis_results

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

