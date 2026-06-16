# --- 1. Cargar librerías ---
library(data.table)
library(dplyr)
library(openxlsx)
library(ggplot2)

setwd("C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_1/GENERO_GLOBAL")

# --- 2. Definir ruta del archivo ---
archivo <- "C:/Users/labneurofisiologia/Desktop/Vane_coassembly/results/tables/Vane_coassembly.genus.allfilter.abund.tsv"

# --- 3. Leer archivo de abundancia ---
abund <- fread(archivo, sep = "\t", header = TRUE, fill = TRUE)

# --- 3.1 Verificar número de filas antes del filtrado ---
cat("Filas antes del filtrado:", nrow(abund), "\n")

# --- 3.2 Eliminar filas que pertenezcan a k_Viruses o k_Eukaryota ---
abund <- abund[!grepl("k_Viruses|k_Eukaryota", abund$V1), ]

# --- 3.3 Verificar número de filas después del filtrado ---
cat("Filas después del filtrado:", nrow(abund), "\n")

# --- 4. Extraer el nombre del género desde la columna taxonómica ---
abund$Genus <- sub(".*g_", "", abund$V1)                # tomar lo que está después de "g_"
abund$Genus <- gsub("\\(.*\\)", "", abund$Genus)        # quitar paréntesis
abund$Genus <- trimws(abund$Genus)                      # eliminar espacios extra

# --- 5. Extraer el phylum desde la columna taxonómica ---
abund$Phylum <- sub(".*p_", "", abund$V1)
abund$Phylum <- sub(";.*", "", abund$Phylum)
abund$Phylum <- trimws(abund$Phylum)

# --- 5. Identificar columnas numéricas (abundancias por muestra) ---
cols_num <- sapply(abund, is.numeric)

# --- 6. Calcular abundancia total por género (sumando columnas numéricas) ---
abund$Total <- rowSums(abund[, ..cols_num], na.rm = TRUE)

# --- 8. Agrupar por género y phylum ---
abund_sum <- abund %>%
  group_by(Genus, Phylum) %>%
  summarise(Total = sum(Total, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(Total))

# --- 8. Calcular porcentaje relativo ---
total_global <- sum(abund_sum$Total, na.rm = TRUE)
abund_sum <- abund_sum %>%
  mutate(Porcentaje = (Total / total_global) * 100)

# --- 9. Guardar resultados en un archivo Excel ---
salida_excel <- "C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_1/GENERO_GLOBAL"

write.xlsx(
  list(
    "Resumen_por_Genero" = abund_sum,   # Hoja 1: resumen total y porcentual
    "Datos_originales" = abund           # Hoja 2: tabla original con Totales
  ),
  file = salida_excel,
  rowNames = FALSE
)

cat("✅ Archivo Excel creado exitosamente:\n", salida_excel, "\n")

head(abund_sum)

# --- 10. Crear gráfica con los 20 géneros más abundantes ---
top20 <- abund_sum %>% 
  slice_max(order_by = Total, n = 20)

# Ordenar niveles para que aparezcan de mayor a menor en el gráfico
top20$Genus <- factor(top20$Genus, levels = top20$Genus[order(top20$Total)])

# Crear etiquetas en cursiva para los géneros
top20$Genus_label <- paste0("italic('", top20$Genus, "')")

# --- 11. Graficar ---
# ================================================================
# GRAFICA 1: 20 géneros más abundantes (color uniforme)
# ================================================================
p <- ggplot(top20, aes(x = Genus, y = Porcentaje)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  theme_minimal(base_size = 12) +
  labs(
    title = "20 géneros más abundantes",
    x = "Género",
    y = "Porcentaje relativo (%)"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 10)
  )

# Mostrar gráfica
print(p)

# --- 12. Guardar la gráfica como imagen ---
ggsave("C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_1/GENERO_GLOBAL/Top20_Generos_Abundantes1.png",
       plot = p, width = 8, height = 6, dpi = 300)

# ================================================================
# GRAFICA 2: 20 géneros más abundantes, coloreados por Phylum
# ================================================================

# Ordenar de mayor a menor abundancia
top20 <- top20 %>%
  arrange(desc(Total))

# Definir orden de los factores
top20$Genus <- factor(
  top20$Genus,
  levels = rev(top20$Genus)
)

# Etiquetas en cursiva
top20$Genus_label <- paste0("italic('", top20$Genus, "')")

# Gráfico
p2 <- ggplot(top20,
             aes(x = Genus,
                 y = Porcentaje,
                 fill = Phylum)) +
  
  geom_bar(stat = "identity") +
  
  coord_flip() +
  
  scale_x_discrete(
    labels = function(x)
      parse(text = top20$Genus_label[
        match(x, top20$Genus)
      ])
  ) +
  
  theme_minimal(base_size = 12) +
  
  labs(
    title = "20 géneros más abundantes por Phylum",
    x = "Género",
    y = "Porcentaje relativo (%)",
    fill = "Phylum"
  ) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    axis.text.y = element_text(size = 10),
    legend.position = "right"
  )

# Mostrar gráfico
print(p2)

# Guardar imagen
ggsave(
  "C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_1/GENERO_GLOBAL/Top20_Generos_por_Phylum.png",
  plot = p2,
  width = 8,
  height = 6,
  dpi = 300
)

cat("🌈 Gráfica guardada correctamente\n")

cat("🌈 Gráfica 2 guardada como 'Top20_Generos_por_Phylum.png'\n")

cat("📊 Gráfica guardada en la carpeta como 'Top20_Generos_Abundantes.png'\n")
