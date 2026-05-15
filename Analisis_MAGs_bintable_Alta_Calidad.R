# ==============================================================
#   ANÁLISIS DE MAGs A PARTIR DE ARCHIVO .bintable DE SQUEEZEMETA
# ==============================================================

# --- Librerías necesarias ---
library(readr)
library(dplyr)
library(ggplot2)
library(tidyr)
library(stringr)
library(openxlsx)
library(RColorBrewer)

# --- Ruta del archivo de entrada ---
archivo <- "C:/Users/labneurofisiologia/Desktop/Vane_coassembly/results/18.Vane_coassembly.bintable"

# --- Carpeta de salida ---
out_dir <- "C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_1/BINS"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================
# 1️⃣ DETECCIÓN Y CARGA DEL ARCHIVO
# ==============================================================

# Saltar líneas con "#" (comentarios)
lineas <- readLines(archivo)
lineas_validas <- lineas[!grepl("^#", lineas)]
temp <- tempfile(fileext = ".tsv")
writeLines(lineas_validas, temp)

# Cargar con detección automática de encabezado
primera_linea <- readLines(temp, n = 1)
if (grepl("Bin|Completeness|Contamination|Tax", primera_linea, ignore.case = TRUE)) {
  message("✅ Se detectó encabezado en el archivo.")
  df <- read_delim(temp, delim = "\t", show_col_types = FALSE)
} else {
  message("⚠ No se detectó encabezado. Asignando nombres genéricos...")
  df <- read_delim(temp, delim = "\t", col_names = FALSE, show_col_types = FALSE)
  colnames(df) <- paste0("V", seq_len(ncol(df)))
}

# ==============================================================
# 2️⃣ LIMPIEZA DE NOMBRES DE COLUMNAS
# ==============================================================

colnames(df) <- gsub(" ", "_", colnames(df))
colnames(df) <- gsub("\\.", "_", colnames(df))
colnames(df) <- gsub("%", "perc", colnames(df))
colnames(df) <- gsub("Tax$", "Taxonomy", colnames(df))
colnames(df) <- gsub("Tax_16S", "Taxonomy_16S", colnames(df))

# Mostrar nombres detectados
message("🧩 Columnas detectadas en el archivo:")
print(colnames(df))

# --- Asegurar columnas clave ---
col_check <- c("Completeness", "Contamination", "Taxonomy")
if (!all(col_check %in% colnames(df))) {
  stop("❌ El archivo no contiene columnas clave: Completeness, Contamination o Taxonomy.")
} else {
  message("✅ Columnas clave encontradas correctamente.")
}

# Reemplazar NAs por 0
df[is.na(df)] <- 0

# ==============================================================
# 🚫  Filtrar Virus y Eucariotas
# ==============================================================

if ("Taxonomy" %in% colnames(df)) {
  df <- df[!grepl("^k_Viruses|^k_Eukaryota", df$Taxonomy, ignore.case = TRUE), ]
  message("🧬 Se eliminaron registros de Virus y Eucariotas.")
} else {
  message("⚠ No se encontró columna 'Taxonomy', no se pudo filtrar Virus/Eucariotas.")
}

# ==============================================================
# 3️⃣ CLASIFICACIÓN DE CALIDAD DE MAGs (MIMAG)
# ==============================================================

df <- df %>%
  mutate(Calidad = case_when(
    Completeness >= 90 & Contamination <= 5  ~ "Alta",
    Completeness >= 70 & Contamination <= 10 ~ "Media",
    TRUE                                    ~ "Baja"
  ))

# ==============================================================
# 4️⃣ TAXONOMÍA
# ==============================================================

if ("Taxonomy" %in% colnames(df)) {
  df <- df %>%
    mutate(Taxonomy = str_replace_all(Taxonomy, "; ", ";")) %>%
    separate(Taxonomy,
             into = c("Reino", "Filo", "Clase", "Orden", "Familia", "Genero", "Especie"),
             sep = ";", fill = "right", remove = FALSE)
}

# ==============================================================
# 5️⃣ FILTRADO DE MAGs DE ALTA CALIDAD
# ==============================================================

df_alta <- df %>%
  filter(Completeness >= 70, Contamination <= 10)

message("✅ MAGs totales: ", nrow(df))
message("✅ MAGs alta calidad: ", nrow(df_alta))

# ==============================================================
# 6️⃣ GRÁFICOS PRINCIPALES
# ==============================================================

# --- Gráfico 1: Completeness vs Contamination ---
p1 <- ggplot(df, aes(x = Contamination, y = Completeness, color = Calidad)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_hline(yintercept = 70, linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = 10, linetype = "dashed", color = "gray50") +
  labs(title = "Evaluación de calidad de MAGs",
       x = "Contaminación (%)", y = "Completitud (%)") +
  theme_minimal(base_size = 14) +
  scale_color_manual(values = c("Alta" = "#2ca02c", "Media" = "#ff7f0e", "Baja" = "#d62728"))

ggsave(file.path(out_dir, "Calidad_MAGs_Completeness_vs_Contamination.png"),
       plot = p1, width = 8, height = 6, dpi = 300)

# --- Gráfico 2: Conteo de MAGs por filo ---
if ("Filo" %in% names(df)) {
  filo_counts <- df %>%
    group_by(Filo) %>%
    summarise(N = n()) %>%
    arrange(desc(N))
  
  p2 <- ggplot(filo_counts, aes(x = reorder(Filo, N), y = N, fill = Filo)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    labs(title = "Conteo de MAGs por Filo",
         x = "Filo", y = "Número de MAGs") +
    theme_minimal(base_size = 14) +
    theme(legend.position = "none") +
    scale_fill_manual(values = colorRampPalette(brewer.pal(8, "Set3"))(nrow(filo_counts)))
  
  ggsave(file.path(out_dir, "Conteo_MAGs_por_Filo.png"),
         plot = p2, width = 8, height = 6, dpi = 300)
}

# --- Gráfico 3: Tamaño del bin vs número de contigs ---
if (all(c("Length", "Num_contigs") %in% names(df))) {
  p3 <- ggplot(df, aes(x = Num_contigs, y = Length, color = Calidad)) +
    geom_point(size = 3, alpha = 0.8) +
    labs(title = "Relación entre tamaño del bin y número de contigs",
         x = "Número de contigs", y = "Tamaño total (bp)") +
    theme_minimal(base_size = 14) +
    scale_color_manual(values = c("Alta" = "#2ca02c", "Media" = "#ff7f0e", "Baja" = "#d62728"))
  
  ggsave(file.path(out_dir, "Tamano_vs_Contigs_MAGs.png"),
         plot = p3, width = 8, height = 6, dpi = 300)
}

# ==============================================================
# 7️⃣ DETECCIÓN Y VISUALIZACIÓN DE GÉNEROS REPRESENTATIVOS
# ==============================================================

if ("Genero" %in% names(df_alta)) {
  top_genus <- df_alta %>%
    filter(!is.na(Genero) & Genero != "") %>%
    mutate(Quality = Completeness - 5 * Contamination) %>%
    group_by(Genero) %>%
    summarise(
      n_MAGs = n(),
      Mean_Quality = mean(Quality, na.rm = TRUE),
      Mean_Completeness = mean(Completeness),
      Mean_Contamination = mean(Contamination)
    ) %>%
    arrange(desc(n_MAGs), desc(Mean_Quality)) %>%
    slice_head(n = 10)
  
  p4 <- ggplot(top_genus, aes(x = reorder(Genero, -Mean_Quality), y = Mean_Quality, fill = Mean_Completeness)) +
    geom_bar(stat = "identity") +
    geom_text(aes(label = round(Mean_Quality, 1)), vjust = -0.5, size = 3) +
    labs(
      title = "Top 10 géneros más representativos (según MAGs de alta calidad)",
      x = "Género",
      y = "Calidad promedio (Completeness - 5 × Contamination)",
      fill = "Completitud (%)"
    ) +
    theme_minimal(base_size = 13) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(file.path(out_dir, "Top10_Generos_MAGs.png"),
         plot = p4, width = 8, height = 6, dpi = 300)
}

# ==============================================================
# 8️⃣ EXPORTAR RESULTADOS A EXCEL
# ==============================================================

wb <- createWorkbook()
addWorksheet(wb, "MAGs_Todos")
addWorksheet(wb, "MAGs_AltaCalidad")

writeData(wb, "MAGs_Todos", df)
writeData(wb, "MAGs_AltaCalidad", df_alta)

if (exists("filo_counts")) {
  addWorksheet(wb, "Resumen_Filos")
  writeData(wb, "Resumen_Filos", filo_counts)
}

if (exists("top_genus")) {
  addWorksheet(wb, "Top10_Generos")
  writeData(wb, "Top10_Generos", top_genus)
}

saveWorkbook(wb, file.path(out_dir, "Analisis_MAGs_bintable.xlsx"), overwrite = TRUE)

message("✅ Resultados guardados en: ", out_dir)
message("📊 Archivo Excel: Analisis_MAGs_bintable.xlsx")
message("🖼️ Gráficos: Calidad, Filo, Tamaño vs Contigs y Top 10 Géneros")

# ==============================================================
# FIN DEL SCRIPT
# ==============================================================



# --- Lista de géneros de interés ---
generos_interes <- c("genus:Anaerovorax")

# --- Extraer el género del string Taxonomy ---
df$Genus <- sapply(strsplit(df$Taxonomy, ";"), function(x) {
  genus <- grep("g__", x, value = TRUE)
  if (length(genus) == 0) {
    return("Unclassified")
  } else {
    return(str_remove(genus, "g__"))
  }
})

# --- Calcular Quality ---
df$Quality <- df$Completeness - 5 * df$Contamination

# --- Filtrar por géneros de interés ---
df_sel <- df %>%
  filter(tolower(Genus) %in% generos_interes)

# --- Gráfico 4: Calidad promedio por género ---
df_promedio <- df_sel %>%
  group_by(Genus) %>%
  summarise(Quality_mean = mean(Quality, na.rm = TRUE)) %>%
  arrange(desc(Quality_mean))

p_calidad <- ggplot(df_promedio, aes(x = reorder(Genus, -Quality_mean), y = Quality_mean, fill = Quality_mean)) +
  geom_col() +
  coord_flip() +
  scale_fill_gradient(low = "#56B1F7", high = "#132B43") +
  labs(title = "Calidad promedio por género",
       x = "Género",
       y = "Calidad promedio (Completeness - 5×Contamination)") +
  theme_minimal(base_size = 13)

# Guardar
ggsave(file.path(out_dir, "Calidad_promedio_por_genero.png"),
       plot = p_calidad, width = 8, height = 6, dpi = 300)

# --- Gráfico 5: Completeness vs Contamination ---
p_relacion <- ggplot(df_sel, aes(x = Contamination, y = Completeness, color = Genus)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, color = "gray60", linetype = "dashed") +
  labs(title = "Relación entre Completeness y Contamination",
       x = "Contaminación (%)",
       y = "Completitud (%)",
       color = "Género") +
  theme_minimal(base_size = 13)

# Guardar
ggsave(file.path(out_dir, "Completeness_vs_Contamination_generos.png"),
       plot = p_relacion, width = 8, height = 6, dpi = 300)





# --- Revisar qué nombres de géneros existen realmente en tus MAGs ---
if ("Taxonomy" %in% colnames(df)) {
  generos_detectados <- df %>%
    mutate(Genus = str_extract(Taxonomy, "g_[^;]+"),
           Genus = str_remove(Genus, "g_")) %>%
    distinct(Genus) %>%
    arrange(Genus)
  
  print(generos_detectados)
} else {
  message("⚠ No se encontró la columna Taxonomy.")
}
print(generos_detectados, n = Inf)
