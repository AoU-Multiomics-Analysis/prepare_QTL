#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(readr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
argument_names <- c("output_dir", "plot_max", "data_label")
if (!length(args) %in% c(length(argument_names) - 1L, length(argument_names))) {
  stop("Usage: plot.R OUTPUT_DIR PLOT_MAX [DATA_LABEL]", call. = FALSE)
}
names(args) <- argument_names[seq_along(args)]
output_dir <- args[["output_dir"]]
caller_settings <- read_tsv(file.path(output_dir, "caller_settings.tsv"),
                            col_types = cols(.default = col_character()), progress = FALSE)
minimum_coverage <- caller_settings |>
  filter(setting == "min-coverage") |>
  pull(value) |>
  as.integer()
if (length(minimum_coverage) != 1L || is.na(minimum_coverage) || minimum_coverage < 1L) {
  stop("The caller must declare one positive minimum coverage.", call. = FALSE)
}
reference_cutoff <- 10L
if (!grepl("^[0-9]+$", args[["plot_max"]])) {
  stop("PLOT_MAX must be a positive whole number.", call. = FALSE)
}
plot_max <- as.numeric(args[["plot_max"]])
if (!is.finite(plot_max) || plot_max < minimum_coverage) {
  stop(paste("PLOT_MAX must be at least the caller minimum of", minimum_coverage, "reads."), call. = FALSE)
}
data_label <- tolower(args["data_label"])

coverage_runs <- function(data) {
  data |>
    arrange(series, depth) |>
    group_by(series) |>
    mutate(segment = cumsum(depth - lag(depth, default = first(depth)) != 1L)) |>
    ungroup() |>
    add_count(series, segment, name = "segment_size")
}

tail_colors <- c(Median = "#6C747C", `95th percentile` = "#007A78", `99th percentile` = "#60429A")
tail <- read_tsv(
  file.path(output_dir, "tail.tsv"),
  col_types = cols(coverage = col_integer(), donors = col_integer(), median = col_double(),
                   p95 = col_double(), p99 = col_double()),
  show_col_types = FALSE, progress = FALSE
) |>
  filter(between(coverage, minimum_coverage, plot_max)) |>
  pivot_longer(c(median, p95, p99), names_to = "metric", values_to = "methylation") |>
  filter(is.finite(methylation)) |>
  mutate(series = recode(metric, median = "Median", p95 = "95th percentile", p99 = "99th percentile"),
         series = factor(series, levels = names(tail_colors)), depth = coverage) |>
  coverage_runs()

retention_data <- read_tsv(
  file.path(output_dir, "retention.tsv"),
  col_types = cols(target_depth = col_character(), cutoff = col_integer(), donors = col_integer(), retention = col_double()),
  show_col_types = FALSE, progress = FALSE
) |>
  filter(between(cutoff, minimum_coverage, plot_max), is.finite(retention)) |>
  mutate(depth = cutoff, series = if_else(target_depth == "full", "Full depth", paste0(target_depth, " reads"))) |>
  coverage_runs()
target_labels <- retention_data |>
  filter(target_depth != "full") |>
  distinct(target_depth, series) |>
  arrange(as.numeric(target_depth)) |>
  pull(series)
retention_colors <- c(`Full depth` = "#1C2227", setNames(hcl.colors(length(target_labels), "Dark 3"), target_labels))
retention_support <- retention_data |>
  distinct(series, donors)
retention_labels <- setNames(paste0(retention_support$series, " (n=", retention_support$donors, ")"), retention_support$series)
tail_support <- tail |> distinct(depth, donors)

candidate_breaks <- pretty(c(minimum_coverage, plot_max), n = 6)
candidate_breaks <- sort(unique(c(minimum_coverage, reference_cutoff, plot_max, candidate_breaks)))
coverage_breaks <- candidate_breaks[between(candidate_breaks, minimum_coverage, plot_max) &
                                   candidate_breaks == floor(candidate_breaks)]
coverage_axis <- scale_x_continuous(breaks = coverage_breaks, minor_breaks = NULL)
coverage_range <- coord_cartesian(xlim = c(minimum_coverage, plot_max))
reference_line <- geom_vline(xintercept = reference_cutoff, color = "#5C6268", linetype = "dashed", linewidth = 0.4)

panel_theme <- theme_minimal(base_size = 11) +
  theme(
    axis.title = element_text(color = "#232A31"),
    axis.text = element_text(color = "#454E57"),
    axis.ticks = element_line(color = "#747C84", linewidth = 0.3),
    axis.line = element_line(color = "#9FA8AE", linewidth = 0.3),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "#E7EBED", linewidth = 0.4),
    legend.justification = "left",
    legend.key.width = grid::unit(1.1, "lines"),
    plot.margin = margin(6, 10, 5, 8)
  )

tail_plot <- ggplot(tail, aes(depth, methylation, color = series)) +
  reference_line +
  geom_line(data = filter(tail, segment_size > 1), aes(group = interaction(series, segment)), linewidth = 0.7) +
  geom_point(size = 1.5) +
  geom_point(data = filter(tail, series == "95th percentile"), shape = 1, size = 2.45,
             stroke = 0.65, show.legend = FALSE) +
  geom_text(data = tail_support, aes(x = depth, y = -Inf, label = donors), inherit.aes = FALSE,
            vjust = -0.28, size = 2.65, color = "#545E66") +
  expand_limits(y = 0) +
  scale_color_manual(values = tail_colors, limits = names(tail_colors), name = NULL) +
  guides(color = guide_legend(override.aes = list(shape = c(16, 1, 16)))) +
  scale_y_continuous(labels = scales::label_percent(scale = 1), expand = expansion(mult = c(0.13, 0.05))) +
  coverage_axis + coverage_range + panel_theme +
  theme(legend.position = "top") +
  labs(x = "Observed CpG coverage (reads)", y = "Apparent methylation")
if (nrow(tail) == 0L) {
  tail_plot <- tail_plot +
    annotate("label", x = (minimum_coverage + plot_max) / 2, y = 50,
             label = "No CpG scores in this coverage range", color = "#454E57", fill = "white",
             linewidth = 0, size = 3.4) +
    expand_limits(y = c(0, 100)) +
    theme(legend.position = "none")
}

retention_plot <- ggplot(retention_data, aes(depth, retention, color = series)) +
  reference_line +
  geom_step(data = filter(retention_data, series != "Full depth", segment_size > 1),
            aes(group = interaction(series, segment)), linewidth = 0.65) +
  geom_step(data = filter(retention_data, series == "Full depth", segment_size > 1),
            aes(group = segment), linewidth = 0.9) +
  geom_point(data = filter(retention_data, segment_size == 1), size = 1.6) +
  scale_color_manual(values = retention_colors, limits = names(retention_colors),
                     breaks = intersect(names(retention_colors), retention_data$series), name = "Target depth",
                     labels = retention_labels,
                     guide = guide_legend(nrow = ceiling(length(retention_colors) / 5), byrow = TRUE)) +
  scale_y_continuous(limits = c(0, 1), labels = scales::label_percent(),
                     expand = expansion(mult = c(0.015, 0.04))) +
  coverage_axis + coverage_range + panel_theme +
  theme(legend.position = "bottom") +
  labs(x = "Minimum CpG coverage (reads)", y = "Eligible CpGs retained")
if (nrow(retention_data) == 0L) {
  retention_plot <- retention_plot +
    annotate("label", x = (minimum_coverage + plot_max) / 2, y = 0.5,
             label = "No CpG retention estimates in this range", color = "#454E57", fill = "white",
             linewidth = 0, size = 3.4) +
    theme(legend.position = "none")
}

caption <- paste(c(
  if (isTRUE(data_label == "synthetic")) "Synthetic data.",
  if (plot_max >= reference_cutoff) paste("The dashed line marks", reference_cutoff, "reads."),
  paste("The caller minimum is", minimum_coverage, "reads."),
  "Numbers under tail points and n in the legend are contributing donors.",
  "Donor and site support can vary by depth."
), collapse = " ") |> strwrap(width = 103) |> paste(collapse = "\n")
retention_plot <- retention_plot +
  labs(caption = caption) +
  theme(plot.caption = element_text(hjust = 0, color = "#454E57", size = 9, margin = margin(t = 5)))
figure <- (tail_plot / retention_plot) + plot_layout(heights = c(1, 1))

ggsave(file.path(output_dir, "coverage_calibration.pdf"), figure,
       width = 8, height = 6.8, units = "in", bg = "white")
ggsave(file.path(output_dir, "coverage_calibration.png"), figure,
       width = 8, height = 6.8, units = "in", dpi = 300, bg = "white")
