# Draw Figure 3's encodings from the exact values in the summary table.
suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/plot_prevalence.R <result directory>")
out <- args[[1L]]
data <- read.delim(file.path(out, "summary.tsv"), na.strings = c("", "NA"))
stopifnot(nrow(data) == 16L, !anyDuplicated(data[c("habitat", "reference")]))
habitats <- unique(data$habitat)
colours <- setNames(c("#B98614", "#387848", "#36629A", "#A84643"), habitats)
data$habitat <- factor(data$habitat, levels = rev(habitats))
data$source_sample <- factor(data$source_sample, levels = unique(data$source_sample))
origin <- unique(data[c("source_sample", "source_habitat")])
origin$stripe <- length(habitats) + 0.53
seed <- subset(data, habitat == source_habitat & source_status == "detected")
missing <- subset(data, analysed == 0)
complete <- all(data$analysed == data$total)

figure <- ggplot(data, aes(source_sample, habitat)) +
  geom_point(data = subset(data, percent > 0),
             aes(size = percent, fill = mean_rpkm), shape = 21, stroke = 0.25, colour = "#263341") +
  geom_text(data = seed, label = "+", size = 3.2, nudge_y = 0.32) +
  geom_text(data = missing, label = "NA", size = 3, colour = "#636E72") +
  geom_tile(data = origin, aes(source_sample, stripe, colour = source_habitat),
            inherit.aes = FALSE, fill = NA, width = 0.55, height = 0.07, linewidth = 0.9) +
  scale_colour_manual(name = "Reference source", values = colours,
                      guide = guide_legend(override.aes = list(fill = NA))) +
  scale_size_area(name = "Detected (%)", max_size = 12, limits = c(0, 100),
                  breaks = c(10, 25, 50, 75, 100)) +
  scale_fill_gradient(name = "Mean RPKM", low = "#DBEAF2", high = "#14557A") +
  scale_x_discrete(position = "top", drop = FALSE) +
  scale_y_discrete(expand = expansion(add = c(0.55, 0.67)), drop = FALSE) +
  labs(x = "Reference BGC (source sample)", y = NULL,
       title = if (complete) "BGC detection across Microflora Danica habitats" else
         "Microflora Danica BGC detection (incomplete run)",
       caption = "+ Detected in the reference's source sample. NA No samples processed.") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.box = "vertical")
ggsave(file.path(out, "prevalence.pdf"), figure, width = 9.2, height = 4.8)
