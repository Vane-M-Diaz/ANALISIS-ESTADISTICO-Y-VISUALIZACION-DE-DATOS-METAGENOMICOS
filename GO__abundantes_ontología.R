library(dplyr)
library(tidyr)
library(ggplot2)
library(GO.db)
library(AnnotationDbi)

ruta_go <- "C:/Users/labneurofisiologia/Desktop//R/OBJETIVO_2/ANALISIS_EXPRESION_DIFERENCIAL/PERFIL_FUNCIONAL/PFAM/WEGO_input_TEASTGIF_PFAM.txt"
ruta_salida <- "C:/Users/labneurofisiologia/Desktop/R/OBJETIVO_2/ANALISIS_EXPRESION_DIFERENCIAL/PERFIL_FUNCIONAL/PFAM"

dir.create(ruta_salida, showWarnings = FALSE, recursive = TRUE)


go_raw <- read.table(
  ruta_go,
  sep = "\t",
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(go_raw) <- c("ORF", "GO")

head(go_raw)

# ---------------------------------------------------------------
# Quitar duplicados ORF–GO
#----------------------------------------------------------------

go_raw <- go_raw %>% distinct()

go_freq <- go_raw %>%
  count(GO, name = "Frequency") %>%
  arrange(desc(Frequency))

head(go_freq, 10)

# ---------------------------------------------------------------
# Obtener la ontología (BP / MF / CC)
#----------------------------------------------------------------

go_ontology <- AnnotationDbi::select(
  GO.db,
  keys = go_freq$GO,
  columns = c("ONTOLOGY", "TERM"),
  keytype = "GOID"
)

head(go_ontology)


go_freq_annot <- go_freq %>%
  left_join(go_ontology, by = c("GO" = "GOID")) %>%
  filter(!is.na(ONTOLOGY))

# ---------------------------------------------------------------
# Separar por ontología
#----------------------------------------------------------------

go_freq_annot$ONTOLOGY <- recode(
  go_freq_annot$ONTOLOGY,
  BP = "Biological Process",
  MF = "Molecular Function",
  CC = "Cellular Component"
)

#----------------------------------------------------------------
# Top GO terms por categoría
#----------------------------------------------------------------

top_go <- go_freq_annot %>%
  group_by(ONTOLOGY) %>%
  slice_max(order_by = Frequency, n = 20) %>%
  ungroup()


#----------------------------------------------------------------
# GRAFICA
#----------------------------------------------------------------

ggplot(top_go, aes(x = reorder(TERM, Frequency), y = Frequency, fill = ONTOLOGY)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  facet_wrap(~ONTOLOGY, scales = "free_y") +
  theme_bw() +
  labs(
    title = "GO functional classification – Top 100 biológico PFAM (NTPSTGIF vs TEASTGIF)",
    x = "GO term",
    y = "Number of ORFs"
  )


write.csv(
  go_freq_annot,
  file = file.path(ruta_salida, "GO_frequency_NTPSTGIF_vs_TEASTGIF_TOP100_biologico_PFAM.csv"),
  row.names = FALSE
)

ggsave(
  filename = file.path(ruta_salida, "GO_NTPSTGIF_vs_TEASTGIF_TOP100_biologico_PFAM.png"),
  plot = last_plot(),
  width = 12,
  height = 8,
  dpi = 300
)



#----------------------------------------------------------------
# GRAFICA ÚTIL DEL TOP 12 ONTOLOGIA
#----------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(forcats)

top_go_plot <- go_freq_annot %>%
  group_by(ONTOLOGY) %>%
  slice_max(order_by = Frequency, n = 12, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    GO_term = fct_reorder(TERM, Frequency)
  )

top_go_plot %>% count(ONTOLOGY)



p_go <- ggplot(
  top_go_plot,
  aes(x = Frequency, y = GO_term, fill = ONTOLOGY)
) +
  geom_col(width = 0.7) +
  facet_wrap(~ ONTOLOGY, scales = "free_y", ncol = 3) +
  labs(
    title = "GO functional classification – Top 12 biológico",
    subtitle = "NTPSTGIF - TEASTGIF",
    x = "Número de ORFs",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 9),
    legend.position = "none",
    plot.title = element_text(face = "bold")
  )

p_go

ggsave(
  filename = file.path(ruta_salida, "GO_NTPSTGIF_TEASTGIF_TOP12_biologico_PFAM.png"),
  plot = p_go,
  width = 14,
  height = 7,
  dpi = 300
)

