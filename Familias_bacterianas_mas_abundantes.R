# --- 1. Cargar librerías ---
library(data.table)
library(dplyr)
library(openxlsx)
library(ggplot2)

setwd("C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_1/FAMILIA_GLOBAL")

# --- 2. Definir ruta del archivo ---
archivo <- "C:/Users/labneurofisiologia/Desktop/Vane_coassembly/results/tables/Vane_coassembly.family.allfilter.abund.tsv"

# --- 3. Leer archivo de abundancia ---
abund <- fread(archivo, sep = "\t", header = TRUE, fill = TRUE)

# --- 3.1 Verificar número de filas antes del filtrado ---
cat("Filas antes del filtrado:", nrow(abund), "\n")

# --- 3.2 Eliminar filas que pertenezcan a k_Viruses o k_Eukaryota ---
abund <- abund[!grepl("k_Viruses|k_Eukaryota", abund$FAMILIA), ]

# --- 3.3 Verificar número de filas después del filtrado ---
cat("Filas después del filtrado:", nrow(abund), "\n")

# --- 4. Extraer el nombre de la familia desde la columna taxonómica ---
abund$Family <- sub(".*f_", "", abund$FAMILIA)                # tomar lo que está después de "f_"
abund$Family <- gsub("\\(.*\\)", "", abund$Family)        # quitar paréntesis
abund$Family<- trimws(abund$Family)                      # eliminar espacios extra

# --- 5. Extraer el phylum desde la columna taxonómica ---
abund$Phylum <- sub(".*p_", "", abund$FAMILIA)
abund$Phylum <- sub(";.*", "", abund$Phylum)
abund$Phylum <- trimws(abund$Phylum)

# --- 5. Identificar columnas numéricas (abundancias por muestra) ---
cols_num <- sapply(abund, is.numeric)

# --- 6. Calcular abundancia total por familia (sumando columnas numéricas) ---
abund$Total <- rowSums(abund[, ..cols_num], na.rm = TRUE)

# --- 8. Agrupar por familia y phylum ---
abund_sum <- abund %>%
  group_by(Family, Phylum) %>%
  summarise(Total = sum(Total, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(Total))

# --- 8. Calcular porcentaje relativo ---
total_global <- sum(abund_sum$Total, na.rm = TRUE)
abund_sum <- abund_sum %>%
  mutate(Porcentaje = (Total / total_global) * 100)

# --- 9. Guardar resultados en un archivo Excel ---
salida_excel <- "C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_1/FAMILIA_GLOBAL"

write.xlsx(
  list(
    "Resumen_por_Familia" = abund_sum,   # Hoja 1: resumen total y porcentual
    "Datos_originales" = abund           # Hoja 2: tabla original con Totales
  ),
  file = salida_excel,
  rowNames = FALSE
)

cat("✅ Archivo Excel creado exitosamente:\n", salida_excel, "\n")

head(abund_sum)

# --- 10. Crear gráfica con las 20 familias más abundantes ---
top20 <- abund_sum %>% 
  slice_max(order_by = Total, n = 20)

# Ordenar niveles para que aparezcan de mayor a menor en el gráfico
top20$Family <- factor(top20$Family, levels = top20$Family[order(top20$Total)])

# Crear etiquetas en cursiva para los géneros
top20$Family_label <- paste0("italic('", top20$Family, "')")

# --- 11. Graficar ---
# ================================================================
# GRAFICA 1: 20 familias más abundantes (color uniforme)
# ================================================================
p <- ggplot(top20, aes(x = Family, y = Porcentaje)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  theme_minimal(base_size = 12) +
  labs(
    title = "20 familias más abundantes",
    x = "Familia",
    y = "Porcentaje relativo (%)"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 10)
  )

# Mostrar gráfica
print(p)

# --- 12. Guardar la gráfica como imagen ---
ggsave("C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_1/FAMILIA_GLOBAL/Top20_Familias_Abundantes.png",
       plot = p, width = 8, height = 6, dpi = 300)


# ================================================================
# GRAFICA 2: 20 familias más abundantes, coloreados por Phylum
# ================================================================
p2 <- ggplot(top20, aes(x = Family, y = Porcentaje, fill = Phylum)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_minimal(base_size = 12) +
  labs(
    title = "20 familias más abundantes por Phylum",
    x = "Familia",
    y = "Porcentaje relativo (%)",
    fill = "Phylum"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 10)
  )

print(p2)
ggsave("C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_1/FAMILIA_GLOBAL/Top20_Familia_por_Phylum.png",
       plot = p2, width = 8, height = 6, dpi = 300)
# ================================================================
# GRAFICA 2: 20 familias más abundantes, coloreadas por Phylum
# ================================================================
p2 <- ggplot(top20, aes(x = Family, y = Porcentaje, fill = Phylum)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_minimal(base_size = 12) +
  
  # Etiquetas en cursiva SIN invertir el orden
  scale_x_discrete(
    labels = function(x) parse(text = paste0("italic('", x, "')"))
  ) +
  
  labs(
    title = "20 familias más abundantes por Phylum",
    x = "Familia",
    y = "Porcentaje relativo (%)",
    fill = "Phylum"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 10)
  )

print(p2)

ggsave(
  "C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_1/FAMILIA_GLOBAL/Top20_Familia_por_Phylum2.png",
  plot = p2,
  width = 8,
  height = 6,
  dpi = 300
)

cat("🌈 Gráfica 2 guardada como 'Top20_Familias_por_Phylum.png'\n")

cat("📊 Gráfica guardada en la carpeta como 'Top20_Familias_Abundantes.png'\n")

