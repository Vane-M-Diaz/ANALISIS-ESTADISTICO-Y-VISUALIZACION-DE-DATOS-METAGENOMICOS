# ===============================================================
#   ANÁLISIS DE EXPRESIÓN DIFERENCIAL CON DESeq2
#   Incluye:
#   - Filtrado de baja presencia
#   - Comparaciones contra NTPSTGIF
#   - Volcano, MA plots y Heatmaps
#   - Excel con:
#         * Resultados completos por comparación
#         * Sólo COG significativamente diferenciales
#         * Resumen global final
# ===============================================================

library(readr)
library(readxl)
library(dplyr)
library(DESeq2)
library(openxlsx)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(viridis)
library(ComplexHeatmap)
library(tidyr)
library(ashr)
library(tibble)
library(ggrepel)

# ===============================================================
# 1. Rutas de entrada
# ===============================================================
ruta_conteos <- "C:/Users/labneurofisiologia/Desktop/Vane_coassembly/results/tables/Vane_coassembly.COG.abund.tsv"
ruta_condiciones <- "C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_2/ANALISIS_EXPRESION_DIFERENCIAL/BASE_DATOS_TEA_NT_UNIDO.xlsx"

# ===============================================================
# 2. Leer datos de conteos
# ===============================================================
conteos_raw <- read_delim(ruta_conteos, delim = "\t", trim_ws = TRUE)

conteos <- conteos_raw %>% 
  remove_rownames() %>%
  column_to_rownames(var = "...1")

rownames(conteos) <- sub(" .*", "", rownames(conteos))


head(rownames(conteos))


# ===============================================================
# 3. Leer metadatos de condiciones
# ===============================================================
condiciones <- read_excel(ruta_condiciones)

# Agrupar subgrupos (TEACTGIF_1 → TEACTGIF)
condiciones <- condiciones %>%
  mutate(GRUPO_general = gsub("_[0-9]+$", "", Grupo))

colnames(condiciones)


# ===============================================================
# 4. Filtrado de KOs presentes en menos del 10% de muestras
# ===============================================================
n_muestras <- ncol(conteos)
umbral <- 0.10

cogs_baja_presencia <- rowSums(conteos > 0) < (n_muestras * umbral)

conteos_filtrado <- conteos[!cogs_baja_presencia, ]

# ===============================================================
# 5. Alinear muestras entre conteos y condiciones
# ===============================================================
coinciden <- intersect(colnames(conteos_filtrado), condiciones$`Sample`)

conteos_filtrado <- conteos_filtrado[, coinciden]
condiciones <- condiciones %>% filter(`Sample` %in% coinciden)

condiciones <- condiciones[match(colnames(conteos_filtrado), condiciones$`Sample`), ]

# ===============================================================
# 6. Crear objeto DESeq2
# ===============================================================
dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(conteos_filtrado)),
  colData = condiciones,
  design = ~ GRUPO_general
)

# Definir grupo de referencia
dds$GRUPO_general <- relevel(dds$GRUPO_general, ref = "NTPSTGIF")

# Ejecutar análisis
dds <- DESeq(dds)

# Transformación logarítmica para visualización
rld <- rlog(dds, blind = TRUE)

# ===============================================================
# 7. Carpeta de salida
# ===============================================================
ruta_salida <- "C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_2/ANALISIS_EXPRESION_DIFERENCIAL/_COG_3"
dir.create(ruta_salida, showWarnings = FALSE)

# ===============================================================
# 8. Preparar archivo Excel
# ===============================================================
wb <- createWorkbook()

# ===============================================================
# 9. Tabla resumen global
# ===============================================================
niveles <- levels(dds$GRUPO_general)

resumen_final <- data.frame(
  Comparacion = character(),
  Genes_totales = integer(),
  Genes_up = integer(),
  Genes_down = integer(),
  Genes_no_significativos = integer(),
  stringsAsFactors = FALSE
)

# Detectar automáticamente las columnas de las muestras
sample_columns <- names(conteos)[sapply(conteos, is.numeric)]


# ===============================================================
# 10. CICLO DE ANÁLISIS POR COMPARACIÓN
# ===============================================================
for (grupo in niveles[niveles != "NTPSTGIF"]) {
  
  cat("\n>>> Comparando NTPSTGIF vs", grupo, "...\n")
  
  # ---------------------------------------------------------------
  # A. Resultados DESeq2
  # ---------------------------------------------------------------
  res <- results(dds, contrast = c("GRUPO_general", "NTPSTGIF", grupo))
  
  res_shrunk <- lfcShrink(
    dds,
    contrast = c("GRUPO_general", "NTPSTGIF", grupo),
    type = "ashr"
  )
  
  res_df <- as.data.frame(res_shrunk)
  res_df$Gene <- rownames(res_df)
  
  # ---------------------------------------------------------------
  # MA Plot guardado en archivo PNG
  # ---------------------------------------------------------------
  png(
    filename = paste0(
      ruta_salida,
      "/MAplot_COG_NTPSTGIF_vs_", grupo, ".png"
    ),
    width = 900,
    height = 700,
    res = 120
  )
  
  plotMA(
    res_shrunk,
    ylim = c(-5, 5),
    main = paste("MA Plot COG - NTPSTGIF vs", grupo)
  )
  
  dev.off()
  
  
  # ---------------------------------------------------------------
  # B. Guardar resultados completos en Excel
  # ---------------------------------------------------------------
  sheet_name <- paste0("NTPSTGIF_vs_", grupo)
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, res_df)
  
  # ---------------------------------------------------------------
  # C. EXTRA → Guardar solo los significativos en otra hoja
  # ---------------------------------------------------------------
  sig_df <- res_df %>%
    filter(padj < 0.05 & abs(log2FoldChange) > 1)
  
  # ===============================================================
  # GUARDAR PFAMs SIGNIFICATIVOS EN EXCEL
  # ===============================================================
  
  sig_sheet <- paste0("SIG_COG_", grupo)
  
  addWorksheet(wb, sig_sheet)
  
  if (nrow(sig_df) == 0) {
    writeData(
      wb,
      sig_sheet,
      data.frame(
        Mensaje = paste(
          "No se detectaron COGs significativamente diferenciales",
          "para la comparación NTPSTGIF vs", grupo
        )
      )
    )
  } else {
    writeData(wb, sig_sheet, sig_df)
  }
  
  
  # ===============================================================
  # HEATMAP COG POR COMPARACIÓN (FORZADO A GENERARSE)
  # ===============================================================
  
  # Subconjunto de muestras
  muestras_sub <- condiciones %>%
    filter(GRUPO_general %in% c("NTPSTGIF", grupo)) %>%
    pull(Sample)
  
  # -----------------------------
  # Selección de COGs
  # -----------------------------
  if (nrow(sig_df) >= 5) {
    genes_heatmap <- sig_df$Gene
  } else {
    message("⚠️ Usando KOs más variables para heatmap: ", grupo)
    
    vars <- apply(assay(rld)[, muestras_sub], 1, var)
    genes_heatmap <- names(sort(vars, decreasing = TRUE))[1:30]
  }
  
  # -----------------------------
  # Matriz de expresión
  # -----------------------------
  mat_heat <- assay(rld)[genes_heatmap, muestras_sub, drop = FALSE]
  
  # Eliminar filas problemáticas
  mat_heat <- mat_heat[apply(mat_heat, 1, var) > 0, , drop = FALSE]
  
  # Escalado
  mat_heat <- t(scale(t(mat_heat)))
  mat_heat <- mat_heat[complete.cases(mat_heat), , drop = FALSE]
  
  # Si aún así queda vacío → NO se grafica
  if (nrow(mat_heat) < 2) {
    message("❌ Heatmap no generado para ", grupo, ": matriz insuficiente")
  } else {
    
    annotation_col <- data.frame(
      Grupo = condiciones$GRUPO_general[
        match(colnames(mat_heat), condiciones$Sample)
      ]
    )
    rownames(annotation_col) <- colnames(mat_heat)
    
    archivo_heatmap <- paste0(
      ruta_salida,
      "/Heatmap_KO_NTPSTGIF_vs_", grupo, ".png"
    )
    
    png(
      filename = archivo_heatmap,
      width = 2000,
      height = 1600,
      res = 200
    )
    
    pheatmap(
      mat_heat,
      color = colorRampPalette(
        c("#2C7BB6", "white", "#D7191C")
      )(100),
      annotation_col = annotation_col,
      show_rownames = FALSE,
      fontsize_col = 9,
      border_color = NA,
      clustering_method = "complete",
      main = paste("Heatmap KO - NTPSTGIF vs", grupo)
    )
    
    dev.off()
  }
  
  
  # ---------------------------------------------------------------
  # D. Volcano Plot
  # ---------------------------------------------------------------
  res_df$Significativo <- ifelse(
    res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1,
    "Significativo", "No significativo"
  )
  
  volc <- ggplot(res_df, aes(
    x = log2FoldChange,
    y = -log10(padj),
    color = Significativo
  )) +
    geom_point(size = 1.1) +
    theme_minimal() +
    scale_color_manual(values = c("gray", "red")) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(
      title = paste("Volcano Plot - NTPSTGIF vs", grupo),
      x = "log2 Fold Change",
      y = "-log10(padj)"
    )
  
  ggsave(
    paste0(ruta_salida, "/Volcano_NTPSTGIF_vs_", grupo, ".png"),
    volc, width = 8, height = 6
  )
  
  # ---------------------------------------------------------------
  # D. Volcano Plot con etiquetas de los 10 COGs más relevantes por lado
  # ---------------------------------------------------------------
  
  # Clasificación de significancia
  res_df$Significativo <- ifelse(
    res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1,
    "Significativo", "No significativo"
  )
  
  # Paleta pro
  paleta_volcano <- c(
    "No significativo" = "gray80",
    "Significativo" = "#E64B35FF"   # rojo elegante
  )
  
  # ============================
  # Selección top 10 de cada lado
  # ============================
  
  top_up <- res_df %>%
    filter(Significativo == "Significativo", log2FoldChange > 1) %>%
    arrange(padj, desc(log2FoldChange)) %>%
    head(10)
  
  top_down <- res_df %>%
    filter(Significativo == "Significativo", log2FoldChange < -1) %>%
    arrange(padj, log2FoldChange) %>%
    head(10)
  
  # Unir para etiquetar
  to_label <- bind_rows(top_up, top_down)
  
  
  # =====================================================
  # 1️⃣ Volcano estándar | colores y estilo profesional
  # =====================================================
  
  volc1 <- ggplot(res_df, aes(
    x = log2FoldChange,
    y = -log10(padj),
    color = Significativo
  )) +
    geom_point(size = 1.8, alpha = 0.85) +
    theme_minimal(base_size = 13) +
    scale_color_manual(values = paleta_volcano) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
    labs(
      title = paste("Volcano Plot - NTPSTGIF vs", grupo),
      x = "log2 Fold Change",
      y = "-log10(padj)"
    ) +
    theme(
      panel.grid.major = element_line(color = "gray90"),
      panel.grid.minor = element_blank(),
      legend.position = "right",
      plot.title = element_text(face = "bold", size = 16)
    )
  
  
  ggsave(
    paste0(ruta_salida, "/Volcano1_NTPSTGIF_vs_", grupo, "_BASICO.png"),
    volc1, width = 8, height = 6
  )
  
  
  
  # =====================================================
  # 2️⃣ Volcano con etiquetas top 10 por lado
  # =====================================================
  
  volc2 <- volc1 +
    geom_text_repel(
      data = to_label,
      aes(label = Gene),
      size = 3,
      box.padding = 0.35,
      point.padding = 0.25,
      segment.color = "gray40",
      seed = 123
    )
  
  ggsave(
    paste0(ruta_salida, "/Volcano2_NTPSTGIF_vs_", grupo, "_LABELS.png"),
    volc2, width = 8, height = 6
  )
  
  
  
  # =====================================================
  # 3️⃣ Volcano estilo “premium” para publicación
  #     ➜ colores elegantes
  #     ➜ cuadrícula suave
  #     ➜ puntos más grandes
  # =====================================================
  
  paleta_premium <- c(
    "No significativo" = "gray85",
    "Significativo"    = "#4DBBD5FF"   # turquesa científica
  )
  
  volc3 <- ggplot(res_df, aes(
    x = log2FoldChange,
    y = -log10(padj),
    color = Significativo
  )) +
    geom_point(size = 2.3, alpha = 0.9) +
    theme_minimal(base_size = 14) +
    scale_color_manual(values = paleta_premium) +
    geom_vline(xintercept = c(-1, 1), linetype = "dotted", color = "gray55") +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "gray55") +
    labs(
      title = paste("Volcano Plot Premium - NTPSTGIF vs", grupo),
      x = "log2 Fold Change",
      y = "-log10(padj)"
    ) +
    theme(
      panel.grid.major = element_line(color = "gray93"),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 17),
      legend.position = "right"
    ) +
    geom_text_repel(
      data = to_label,
      aes(label = Gene),
      size = 3.1,
      segment.color = "gray60",
      box.padding = 0.4,
      seed = 123
    )
  
  ggsave(
    paste0(ruta_salida, "/Volcano3_NTPSTGIF_vs_", grupo, "_PREMIUM.png"),
    volc3, width = 8, height = 6
  )
  
  # ---------------------------------------------------------------
  # D. Volcano Plot estilo publicación QIIME2/DESeq2
  # ---------------------------------------------------------------
  
  # Clasificación UP / DOWN / NS
  res_df$Significativo <- case_when(
    res_df$padj < 0.05 & res_df$log2FoldChange >= 1  ~ "UP",
    res_df$padj < 0.05 & res_df$log2FoldChange <= -1 ~ "DOWN",
    TRUE ~ "NS"
  )
  
  # Seleccionar top 10 UP y DOWN
  top_up <- res_df %>%
    filter(Significativo == "UP") %>%
    arrange(padj) %>%
    head(10)
  
  top_down <- res_df %>%
    filter(Significativo == "DOWN") %>%
    arrange(padj) %>%
    head(10)
  
  to_label <- bind_rows(top_up, top_down)
  
  # Paleta estilo publicación
  colores_pub <- c(
    "UP" = "#D93F3C",       # rojo elegante
    "DOWN" = "#3C6FD9",     # azul profundo
    "NS" = "gray70"         # gris suave
  )
  
  # Volcano plot
  volc <- ggplot(res_df, aes(
    x = log2FoldChange,
    y = -log10(padj),
    color = Significativo
  )) +
    geom_point(alpha = 0.8, size = 2) +
    scale_color_manual(values = colores_pub) +
    geom_vline(xintercept = c(-1, 1),
               linetype = "dashed", color = "gray50", linewidth = 0.6) +
    geom_hline(yintercept = -log10(0.05),
               linetype = "dashed", color = "gray50", linewidth = 0.6) +
    geom_text_repel(
      data = to_label,
      aes(label = Gene),
      size = 3.5,
      max.overlaps = Inf,
      box.padding = 0.4,
      point.padding = 0.2,
      segment.alpha = 0.5
    ) +
    theme_minimal(base_size = 13) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "gray90"),
      plot.title = element_text(face = "bold", size = 15),
      legend.position = "top"
    ) +
    labs(
      title = paste("Volcano Plot - NTPSTGIF vs", grupo),
      x = "log2 Fold Change",
      y = "-log10(padj)",
      color = ""
    )
  
  # Guardar
  ggsave(
    paste0(ruta_salida, "/Volcano_NTPSTGIF_vs_", grupo, "_COG.png"),
    volc, width = 8, height = 6, dpi = 300
  )
  
}  


# ---------------------------------------------------------------
# F. Resumen numérico
# ---------------------------------------------------------------
total_genes <- nrow(res_df)
up <- sum(res_df$padj < 0.05 & res_df$log2FoldChange > 1, na.rm = TRUE)
down <- sum(res_df$padj < 0.05 & res_df$log2FoldChange < -1, na.rm = TRUE)
no_sig <- total_genes - (up + down)

resumen_final <- rbind(
  resumen_final,
  data.frame(
    Comparacion = paste("NTPSTGIF_vs", grupo),
    Genes_totales = total_genes,
    Genes_up = up,
    Genes_down = down,
    Genes_no_significativos = no_sig
  )
)


# ===============================================================
# 11. Guardar resumen general en el Excel
# ===============================================================
addWorksheet(wb, "Resumen_global")
writeData(wb, "Resumen_global", resumen_final)

# ===============================================================
# 12. Guardar Excel final
# ===============================================================
saveWorkbook(
  wb,
  paste0(ruta_salida, "/Resultados_DESeq2_COG.xlsx"),
  overwrite = TRUE
)



cat("\n\n✔ ANÁLISIS COMPLETADO")

