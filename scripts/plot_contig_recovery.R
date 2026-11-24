suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/plot_contig_recovery.R <result directory>")
out <- args[[1L]]
data <- read.delim(file.path(out, "summary.tsv"), na.strings = "")
stopifnot(!anyDuplicated(data[c("habitat", "reference")]))
data$cell <- ifelse(data$analysed > 0, paste0(data$recovered, "/", data$analysed), "NA")
data$cell[data$origin_status %in% "recovered"] <- paste0(data$cell[data$origin_status %in% "recovered"], "*")
data$habitat <- factor(data$habitat, levels = rev(unique(data$habitat)))
data$reference <- factor(data$reference, levels = unique(data$reference))
origins <- unique(data[c("reference", "origin_sample")])
labels <- setNames(ifelse(is.na(origins$origin_sample), as.character(origins$reference),
                         origins$origin_sample), origins$reference)
figure <- ggplot(data, aes(reference, habitat)) +
  geom_tile(aes(fill = percent), colour = "white") +
  geom_text(aes(label = cell), colour = "#172A35") +
  scale_fill_gradient(name = "Recovered (%)", low = "#F0F5F6", high = "#64B4BE",
                      limits = c(0, 100), na.value = "#E4E7E9") +
  scale_x_discrete(position = "top", labels = labels) +
  labs(x = "Reference BGC (source sample, where known)", y = NULL,
       title = if (all(data$analysed == data$total)) "BGC recovery in assemblies" else
         "BGC recovery in assemblies (incomplete run)",
       caption = "* Recovered in the reference's source sample. NA No samples processed.") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank())
ggsave(file.path(out, "recovery.pdf"), figure, width = 8.5, height = 4.2)
