create_circos_plot <- function(karyotype_file, coords_file) {
  library(circlize)
  library(dplyr)
  library(RColorBrewer)

  karyotype_file <- "/Users/alessandrovalisi/Desktop/SV_Calling/MR841/kariotype_MR841.txt"
  coords_file <- "/Users/alessandrovalisi/Desktop/SV_Calling/MR841/MR841_correct.tabular.csv"

  # Load data
  karyotype_data <- read.table(karyotype_file, sep = " ",
                               col.names = c("type", "dash", "name", "id", "start", "end", "color"))
  coords_data <- read.csv(coords_file, sep = ";")

  # Extract chromosome info
  all_chrs <- karyotype_data %>%
    select(id, end) %>%
    rename(length = end)

  # Assign colors to chromosomes
  get_chr_colors <- function(chr_names) {
    base_colors <- c("Chr1" = "#E41A1C", "Chr2" = "#4DAF4A", "Chr3" = "#377EB8",
                     "Chr4" = "#984EA3", "Chr5" = "#FF7F00")
    n_colors <- length(chr_names)

    if (n_colors > length(base_colors)) {
      additional_colors <- colorRampPalette(c(
        brewer.pal(8, "Set1"), brewer.pal(8, "Set2"),
        brewer.pal(8, "Set3"), brewer.pal(8, "Dark2"))
      )(n_colors - length(base_colors))
      all_colors <- c(base_colors[1:min(length(base_colors), n_colors)], additional_colors)
      names(all_colors) <- chr_names
    } else {
      all_colors <- base_colors[1:n_colors]
      names(all_colors) <- chr_names
    }

    for (chr in chr_names) {
      if (grepl("_RagTag$", chr)) {
        base_chr <- sub("_RagTag$", "", chr)
        if (base_chr %in% names(all_colors)) {
          base_color <- all_colors[base_chr]
          all_colors[chr] <- adjustcolor(base_color, alpha.f = 0.7)
        }
      }
    }
    return(all_colors)
  }

  chr_colors <- get_chr_colors(all_chrs$id)
  all_alignments <- coords_data

  # Circos configuration
  circos.clear()
  circos.par(gap.degree = c(rep(5, nrow(all_chrs)-1), 15),
             cell.padding = c(0, 0, 0, 0), track.margin = c(0.01, 0.01))

  circos_df <- data.frame(factors = all_chrs$id,
                          x1 = 0, x2 = all_chrs$length)

  circos.initialize(factors = circos_df$factors,
                    xlim = cbind(circos_df$x1, circos_df$x2))

  circos.track(factors = all_chrs$id, ylim = c(0, 1),
               track.height = 0.08, bg.col = chr_colors, bg.border = NA,
               panel.fun = function(x, y) {
                 chr_name <- gsub("_RagTag", "", CELL_META$sector.index)
                 circos.text(CELL_META$xcenter, 0.5, chr_name,
                             facing = "clockwise", adj = c(0, 0.5), cex = 0.8, font = 2)
               })

  # Get link color based on identity
  get_link_color <- function(ref_chr, identity) {
    base_color <- if (ref_chr %in% names(chr_colors)) chr_colors[ref_chr] else "gray50"
    alpha <- ifelse(identity >= 99.9, 0.9,
                    ifelse(identity >= 99.5, 0.7,
                           ifelse(identity >= 99.0, 0.5,
                                  ifelse(identity >= 98.0, 0.4, 0.3))))
    adjustcolor(base_color, alpha.f = alpha)
  }

  # Intra-chromosomal threshold
  threshold <- 1000000  # 1Mb
  highlight_color <- "yellow"

  for (i in 1:nrow(all_alignments)) {
    ref_chr <- all_alignments$ref_id[i]
    query_chr <- all_alignments$query_id[i]

    ref_start <- all_alignments$ref_start[i]
    ref_end   <- all_alignments$ref_end[i]
    query_start <- all_alignments$query_start[i]
    query_end   <- all_alignments$query_end[i]

    identity <- all_alignments$percent_identity[i]

    # Determine if it’s a large intra-chromosomal translocation
    base_ref <- sub("_RagTag$", "", ref_chr)
    base_query <- sub("_RagTag$", "", query_chr)
    is_same_chr <- base_ref == base_query
    diff_coords <- abs(ref_start - query_start) > threshold ||
      abs(ref_end - query_end) > threshold

    link_col <- if (is_same_chr && diff_coords) highlight_color else get_link_color(ref_chr, identity)

    circos.link(ref_chr, c(ref_start, ref_end),
                query_chr, c(query_start, query_end),
                col = link_col, border = NA, h.ratio = 0.4)
  }

  # Add title and legends
  title(main="AV1166 vs WT Col",
        sub=paste0("Intra-chromosomal translocations >1Mb in RED (", nrow(all_alignments), " links)"),
        cex.main=1.2, font.main=2)

  legend("bottomright", title="Chromosome Colors",
         legend = names(chr_colors)[1:min(10, length(chr_colors))],
         fill = chr_colors[1:min(10, length(chr_colors))],
         cex = 0.7, bty = "n", border = NA,
         ncol = ifelse(length(chr_colors) > 5, 2, 1))

  transparency_colors <- sapply(c(99.9, 99.5, 99.0, 98.0, 97.0),
                                function(x) get_link_color("Chr1", x))

  legend("bottomleft", title="Link Identity Transparency",
         legend = c(">99.9%", "99.5–99.9%", "99.0–99.5%", "98.0–99.0%", "<98.0%"),
         fill = transparency_colors,
         cex = 0.7, bty = "n", border = NA)
}
