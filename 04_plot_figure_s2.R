library(circlize)
library(dplyr)

draw_panel <- function(karyotype_file, coords_file, sector_order, sector_labels,
                       sector_colors, gap_sectors, start_deg, panel_letter) {
  karyotype_data <- read.table(karyotype_file, sep = " ",
                               col.names = c("type", "dash", "name", "id", "start", "end", "color"))
  coords_data <- read.csv(coords_file, sep = ";")

  all_chrs <- karyotype_data %>%
    filter(id %in% sector_order) %>%
    mutate(id = factor(id, levels = sector_order)) %>%
    arrange(id) %>%
    mutate(id = as.character(id)) %>%
    select(id, end) %>%
    rename(length = end)

  coords_data <- coords_data %>%
    filter(query_id %in% all_chrs$id, ref_id %in% all_chrs$id)

  circos.clear()
  gaps <- ifelse(all_chrs$id %in% gap_sectors, 15, 3)
  circos.par(start.degree = start_deg,
             gap.degree = gaps,
             cell.padding = c(0, 0, 0, 0),
             track.margin = c(0.01, 0.01))

  circos.initialize(factors = all_chrs$id, xlim = cbind(0, all_chrs$length))

  circos.track(factors = all_chrs$id, ylim = c(0, 1),
               track.height = 0.08,
               bg.col = sector_colors[all_chrs$id],
               bg.border = NA,
               panel.fun = function(x, y) {
                 lbl <- sector_labels[CELL_META$sector.index]
                 circos.text(CELL_META$xcenter, 0.5, lbl,
                             facing = "bending.inside", niceFacing = TRUE,
                             cex = 0.85, font = 1, col = "black")
               })

  for (i in 1:nrow(coords_data)) {
    ref_chr <- coords_data$ref_id[i]
    query_chr <- coords_data$query_id[i]
    link_col <- adjustcolor(sector_colors[ref_chr], alpha.f = 0.85)
    circos.link(ref_chr, c(coords_data$ref_start[i], coords_data$ref_end[i]),
                query_chr, c(coords_data$query_start[i], coords_data$query_end[i]),
                col = link_col, border = NA, h.ratio = 0.55)
  }

  text(-0.95, 0.95, panel_letter, cex = 1.6, font = 2)
}

pdf("Figure_S2_reproduced.pdf", width = 14, height = 7)
par(mfrow = c(1, 2), mar = c(1, 1, 1, 1))

# Panel A: F8
f8_order <- c("F8_5_RagTag", "F8_4_RagTag", "F8_3_1_3_RagTag", "F8_2_RagTag",
              "Chr1", "Chr2", "Chr3", "Chr4", "Chr5")
draw_panel(
  "F8_true_karyotype.txt", "F8_true_coords_5kb.csv", f8_order,
  setNames(c("F8-5", "F8-4", "F8-3/1/3", "F8-2", "Col-1", "Col-2", "Col-3", "Col-4", "Col-5"), f8_order),
  setNames(c("#F5A65B", "#9E7BB5", "#6BA3D6", "#7CC077", "#D92B2B", "#4DAF4A", "#377EB8", "#8C569B", "#F28E2B"), f8_order),
  c("F8_2_RagTag", "Chr5"), 180, "A"
)

# Panel B: T8
t8_order <- c("T8_1_3_RagTag", "T8_2_RagTag", "T8_4_RagTag", "T8_5_3_RagTag",
              "Chr1", "Chr2", "Chr3", "Chr4", "Chr5")
draw_panel(
  "T8_synth_karyotype.txt", "T8_synth_coords_5kb.csv", t8_order,
  setNames(c("T8-1/3", "T8-2", "T8-4", "T8-5/3", "ku-1", "ku-2", "ku-3", "ku-4", "ku-5"), t8_order),
  setNames(c("#E85D66", "#7CC077", "#9E7BB5", "#F5A65B", "#D92B2B", "#4DAF4A", "#377EB8", "#8C569B", "#F28E2B"), t8_order),
  c("T8_5_3_RagTag", "Chr5"), 172, "B"
)

dev.off()
