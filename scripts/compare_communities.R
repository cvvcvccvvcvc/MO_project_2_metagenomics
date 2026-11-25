suppressPackageStartupMessages(library(ggplot2))

bray_curtis <- function(profiles) {
  totals <- rowSums(profiles)
  # For nonnegative values the Bray–Curtis numerator is the Manhattan distance.
  as.matrix(dist(profiles, method = "manhattan")) / outer(totals, totals, "+")
}

percentile <- function(value, background) {
  100 * mean((value > background) + 0.5 * (value == background))
}

geographic_km <- function(first, second) {
  radians <- pi / 180
  latitude <- (second$latitude - first$latitude) * radians
  longitude <- (second$longitude - first$longitude) * radians
  term <- sin(latitude / 2)^2 + cos(first$latitude * radians) *
    cos(second$latitude * radians) * sin(longitude / 2)^2
  2 * 6371.0088 * asin(sqrt(pmin(term, 1)))
}

compare_habitat <- function(samples, profiles) {
  ids <- samples$field_sample
  selected <- profiles[ids, , drop = FALSE]
  selected <- selected[, colSums(selected) > 0, drop = FALSE]
  distances <- bray_curtis(selected)
  background <- which(samples$role == "background")
  cases <- which(samples$role != "background")
  background_distances <- distances[background, background, drop = FALSE]
  diag(background_distances) <- NA_real_
  background_medians <- apply(background_distances, 1, median, na.rm = TRUE)

  comparisons <- lapply(cases, function(i) {
    focal <- samples[i, , drop = FALSE]
    controls <- samples[background, , drop = FALSE]
    geographic <- geographic_km(focal, controls)
    nearest <- order(geographic, controls$field_sample)[1]
    median_distance <- median(distances[i, background])
    cbind(focal, background_n = length(background), profile_fragments = attr(profiles, "totals")[ids[i]],
          median_bray_to_background = median_distance,
          typical_background_median_bray = median(background_medians),
          dissimilarity_percentile = percentile(median_distance, background_medians),
          background_median_clean_reads = median(controls$clean_reads),
          clean_reads_percentile = percentile(focal$clean_reads, controls$clean_reads),
          nearest_background = controls$field_sample[nearest],
          nearest_background_km = geographic[nearest],
          nearest_background_bray = distances[i, background[nearest]],
          nearest_background_clean_reads = controls$clean_reads[nearest])
  })

  ordination <- cmdscale(as.dist(distances), k = 2, eig = TRUE, add = TRUE)
  stopifnot(ncol(ordination$points) == 2L)
  axis_percent <- 100 * ordination$eig[1:2] / sum(ordination$eig[ordination$eig > 0])
  points <- cbind(samples[, c("field_sample", "habitat", "role")],
                  axis1 = ordination$points[, 1], axis2 = ordination$points[, 2],
                  axis1_percent = axis_percent[1], axis2_percent = axis_percent[2],
                  cailliez_constant = ordination$ac)
  pairs <- if (length(cases) > 1L) {
    indices <- combn(cases, 2)
    data.frame(habitat = samples$habitat[1], first = ids[indices[1, ]], second = ids[indices[2, ]],
               distance_km = geographic_km(samples[indices[1, ], ], samples[indices[2, ], ]),
               bray_curtis = distances[t(indices)])
  }
  list(comparisons = do.call(rbind, comparisons), points = points, pairs = pairs)
}

habitat_panel <- function(points) {
  background <- subset(points, role == "background")
  cases <- subset(points, role != "background")
  ggplot(points, aes(axis1, axis2)) +
    geom_point(data = background, colour = "#82919A", alpha = 0.6, size = 1.45) +
    geom_point(data = cases, aes(shape = role, fill = role), colour = "#122733", size = 3.3) +
    geom_text(data = cases, aes(label = field_sample), vjust = -1.05, size = 3.05, colour = "#122733") +
    scale_shape_manual(values = c(source_mag = 22, short_read_detection = 24), guide = "none") +
    scale_fill_manual(values = c(source_mag = "#E68E49", short_read_detection = "#55ABBC"), guide = "none") +
    scale_x_continuous(expand = expansion(mult = 0.14)) +
    scale_y_continuous(expand = expansion(mult = 0.12)) +
    coord_equal() +
    labs(title = points$habitat[1],
         subtitle = sprintf("%d background samples", nrow(background)),
         x = sprintf("PCoA 1 (%.1f%%)", points$axis1_percent[1]),
         y = sprintf("PCoA 2 (%.1f%%)", points$axis2_percent[1])) +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank(),
          plot.margin = margin(7, 12, 7, 12))
}

render_panels <- function(panels, path) {
  if (endsWith(path, ".png")) {
    png(path, width = 11, height = 8.5, units = "in", res = 180)
  } else {
    pdf(path, width = 11, height = 8.5)
  }
  on.exit(dev.off())
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    3, 2, heights = grid::unit(c(0.63, 1, 1), c("inches", "null", "null")))))
  title_area <- grid::viewport(layout.pos.row = 1, layout.pos.col = 1:2)
  grid::grid.text("Microbiome composition within each habitat",
                  y = 0.68, gp = grid::gpar(fontsize = 16, fontface = "bold"), vp = title_area)
  grid::grid.text("Grey circle  Background   |   Orange square  Source MAG   |   Blue triangle  Short-read detection",
                  y = 0.24, gp = grid::gpar(fontsize = 10), vp = title_area)
  for (i in seq_along(panels)) {
    print(panels[[i]], vp = grid::viewport(layout.pos.row = 2 + (i - 1) %/% 2,
                                         layout.pos.col = 1 + (i - 1) %% 2))
  }
}

write_tsv <- function(table, path) {
  write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)
}

main <- function(args) {
  if (length(args) != 2L) stop("Usage: Rscript compare_communities.R <prepared inputs> <output>")
  samples <- read.delim(file.path(args[1], "samples.tsv"))
  counts <- t(as.matrix(read.delim(file.path(args[1], "counts.tsv"), row.names = 1,
                                    check.names = FALSE)))
  stopifnot(identical(rownames(counts), samples$field_sample), !anyNA(counts), all(counts >= 0))
  totals <- rowSums(counts)
  stopifnot(all(totals > 0))
  profiles <- sqrt(counts / totals)
  attr(profiles, "totals") <- totals

  habitats <- c("Wooded dunes", "Bog woodland", "Atlantic salt meadows", "Calcareous grassland")
  stopifnot(setequal(samples$habitat, habitats))
  results <- lapply(habitats, function(habitat) {
    compare_habitat(samples[samples$habitat == habitat, ], profiles)
  })
  points <- lapply(results, `[[`, "points")
  panels <- lapply(points, habitat_panel)
  write_tsv(do.call(rbind, lapply(results, `[[`, "comparisons")), file.path(args[2], "comparison.tsv"))
  write_tsv(do.call(rbind, lapply(results, `[[`, "pairs")), file.path(args[2], "salt_pairs.tsv"))
  write_tsv(do.call(rbind, points), file.path(args[2], "pcoa_points.tsv"))
  for (format in c("pdf", "png")) {
    render_panels(panels, file.path(args[2], paste0("community_pcoa.", format)))
  }
  writeLines(c(paste("R", getRversion(), sep = "\t"),
               paste("ggplot2", packageVersion("ggplot2"), sep = "\t")),
             file.path(args[2], "software.tsv"))
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
