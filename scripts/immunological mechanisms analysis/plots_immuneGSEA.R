# Nombre Maria Granados Presa
# Fecha 21 Dec 2026
# Immunological response in neuroblastome cells treated with
# lipophilic and ethanolic fungal extracts (2 parallel treatment comparison)
# PLOTS

library(ggplot2)
library(dplyr)
library(stringr)
library(patchwork)

# 1. Load your clean GSEA results and keep ONLY Treatment vs Vehicle contrasts
df <- read.csv("~/Library/CloudStorage/OneDrive-UVG/research_UVG/cancer_researchUVG/GSEA_immune_contrasts.csv")

df_plot <- df %>%
  filter(Contrast %in% c("Lipo_vs_Veh_6h", "Lipo_vs_Veh_24h", "Etoh_vs_Veh_6h", "Etoh_vs_Veh_24h")) %>%
  mutate(
    core_count  = str_count(core_enrichment, "/") + 1,
    ratio_label = paste0(core_count, "/", setSize),
    Database    = recode(Database, "GO-BP" = "GO BP"),
    Database    = factor(Database, levels = c("GO BP", "KEGG", "Reactome"))
  )

# Save the clean 4-contrast table (excluding Lipo_vs_Etoh)
write.csv(df_plot,
          "~/Library/CloudStorage/OneDrive-UVG/research_UVG/cancer_researchUVG/GSEA_immune_Treat_vs_Veh_ONLY.csv",
          row.names = FALSE)

# 2. Plotting function matching your exact caption rules (up to 6 terms per database)
plot_gsea_panel <- function(contrast_name, max_per_db = 6) {
  
  plot_data <- df_plot %>%
    filter(Contrast == contrast_name) %>%
    group_by(Database) %>%
    arrange(p.adjust, desc(abs(NES))) %>% # Prioritizes most significant terms per database
    slice_head(n = max_per_db) %>%
    ungroup() %>%
    mutate(
      y_id = paste0(Description, "___", Database),
      y_id = reorder(y_id, NES)
    )
  
  ggplot(plot_data, aes(x = NES, y = y_id, fill = Database)) +
    geom_col(width = 0.65) +
    geom_vline(xintercept = 0, color = "black", linewidth = 0.5) +
    geom_text(
      aes(
        label = ratio_label,
        hjust = ifelse(NES >= 0, -0.15, 1.15)
      ),
      size = 3.2,
      color = "black"
    ) +
    scale_y_discrete(labels = function(x) sub("___.*", "", x)) +
    scale_fill_manual(
      name   = "Base de datos",
      values = c("GO BP" = "#F8766D", "KEGG" = "#00BA38", "Reactome" = "#619CFF"),
      drop   = FALSE
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.20, 0.20))) +
    labs(
      x = "Puntaje de enriquecimiento normalizado (NES)",
      y = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.text.y     = element_text(color = "black", face = "bold", size = 10),
      axis.text.x     = element_text(color = "black"),
      axis.line.y     = element_line(color = "black"),
      legend.position = "bottom",
      legend.title    = element_text(face = "bold")
    )
}

# 3. Build Figure for LIPOPHILIC fraction: A) 6 hours, B) 24 hours
p_lipo_6h  <- plot_gsea_panel("Lipo_vs_Veh_6h",  max_per_db = 6)
p_lipo_24h <- plot_gsea_panel("Lipo_vs_Veh_24h", max_per_db = 6)

fig_lipophilic <- (p_lipo_6h + theme(legend.position = "none")) /
  p_lipo_24h +
  plot_layout(heights = c(10, 18)) +
  plot_annotation(tag_levels = "A", tag_suffix = ")")

# 4. Build Figure for ETHANOLIC fraction: A) 6 hours, B) 24 hours
p_etoh_6h  <- plot_gsea_panel("Etoh_vs_Veh_6h",  max_per_db = 6)
p_etoh_24h <- plot_gsea_panel("Etoh_vs_Veh_24h", max_per_db = 6)

fig_ethanolic <- (p_etoh_6h + theme(legend.position = "none")) /
  p_etoh_24h +
  plot_layout(heights = c(3, 18)) +
  plot_annotation(tag_levels = "A", tag_suffix = ")")

# Preview both figures
print(fig_lipophilic)
print(fig_ethanolic)

# 5. Export high-resolution figures
out_dir <- "~/Library/CloudStorage/OneDrive-UVG/research_UVG/cancer_researchUVG/"
ggsave(paste0(out_dir, "Fig_Lipophilic_6h_vs_24h_Immune.png"), fig_lipophilic, width = 11, height = 12, dpi = 300)
ggsave(paste0(out_dir, "Fig_Ethanolic_6h_vs_24h_Immune.png"),  fig_ethanolic,  width = 11, height = 11, dpi = 300)

