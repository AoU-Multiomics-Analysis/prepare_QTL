#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(grid)
  library(readr)
  library(scales)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript plot_cohort.R OUTPUT_DIR")
}
output_dir <- args[[1]]

read_output <- function(filename, ...) {
  path <- file.path(output_dir, filename)
  read_tsv(path, ..., show_col_types = FALSE, progress = FALSE)
}

settings <- read_output("settings.tsv", col_types = cols(.default = col_character()))
numeric_setting <- function(name, lower, upper = Inf, default = NULL) {
  stored_value <- settings$value[settings$setting == name]
  value <- if (length(stored_value)) as.numeric(stored_value) else default
  if (length(value) != 1L || !is.finite(value) || value < lower || value > upper) {
    stop("Invalid plot setting ", name)
  }
  value
}

score_cutoff <- numeric_setting("score_cutoff_pct", 0, 100)
contig_length <- numeric_setting("contig_length", 1)
min_donors <- numeric_setting("min_donors", 1)
boundary_exclude_bp <- numeric_setting("boundary_exclude_bp", 0, floor((contig_length - 1) / 2),
                                       default = 0)
if (boundary_exclude_bp != floor(boundary_exclude_bp)) {
  stop("The boundary exclusion must be a whole number of base pairs")
}
score_colors <- c("20%" = "#2A63A0", "30%" = "#138075", "40%" = "#98702B", "50%" = "#8B343A")
score_values <- as.numeric(sub("%", "", names(score_colors)))
ink <- "#263039"
slate <- "#4C667A"
burnt <- "#984821"
grid_color <- "#E5E9EC"

base_theme <- theme_minimal(base_size = 8.5, base_family = "sans") +
  theme(
    axis.title = element_text(color = ink, size = 8.5),
    axis.text = element_text(color = ink, size = 7),
    axis.line = element_line(color = "#9AA4AB", linewidth = 0.27),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = grid_color, linewidth = 0.28),
    plot.tag = element_text(color = ink, face = "bold", size = 12),
    plot.tag.position = c(0.025, 0.985),
    legend.position = "top",
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 7),
    legend.key.height = unit(3, "mm"),
    legend.key.width = unit(4.5, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(12, 8, 5, 22)
  )

empty_panel <- function(message) {
  tibble(x = 0.5, y = 0.5) |>
    ggplot(aes(x, y)) +
    annotate("text", x = 0.5, y = 0.5, label = message, color = slate, size = 3) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    theme_void()
}

with_support <- function(rows) {
  mutate(rows, sparse = exceedance_donors < min_donors)
}
support_shapes <- scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), guide = "none")

make_circos <- function(sites) {
  if (
    !nrow(sites) || n_distinct(sites$chrom) != 1L ||
    any(!is.finite(sites$mean_score_pct)) ||
    any(sites$mean_score_pct < 0 | sites$mean_score_pct > 100) ||
    any(sites$begin < 0 | sites$begin >= sites$end | sites$end > contig_length)
  ) {
    stop("Invalid full-depth CpG sites for circular plotting")
  }

  # BED coordinates advance clockwise from the top of the plot.
  angle_at <- function(position) pi / 2 - 2 * pi * position / contig_length
  inner <- 0.46
  outer <- 1
  max_ring_score <- max(pretty(c(0, max(1, sites$mean_score_pct)), n = 3))
  ring_scores <- seq(0, max_ring_score, length.out = 3)
  radius_at <- function(score) inner + (outer - inner) * score / max_ring_score

  boundary_layer <- if (boundary_exclude_bp > 0) {
    # Negative coordinates continue around the origin from the end of chrM.
    arc <- angle_at(seq(-boundary_exclude_bp, boundary_exclude_bp, length.out = 121))
    sector <- tibble(angle = c(arc, rev(arc)), radius = rep(c(outer, inner), each = length(arc))) |>
      mutate(x = radius * cos(angle), y = radius * sin(angle))
    boundary_label <- paste0("±", format(boundary_exclude_bp, trim = TRUE, scientific = FALSE), " bp excluded")
    list(
      geom_polygon(data = sector, aes(x, y), fill = "#DEE4E8"),
      annotate("text", x = 0, y = 1.32, label = boundary_label, color = slate, size = 2.4)
    )
  }

  stems <- sites |>
    mutate(angle = angle_at((begin + end) / 2),
           x = inner * cos(angle), y = inner * sin(angle),
           end_x = radius_at(mean_score_pct) * cos(angle),
           end_y = radius_at(mean_score_pct) * sin(angle),
           excluded = boundary_exclude_bp > 0 &
             (begin < boundary_exclude_bp | begin + 2 > contig_length - boundary_exclude_bp),
           stem_color = if_else(excluded, "#697B89", burnt))
  rings <- crossing(score = ring_scores, angle = seq(0, 2 * pi, length.out = 361)) |>
    mutate(x = radius_at(score) * cos(angle), y = radius_at(score) * sin(angle))
  tick_positions <- pretty(c(0, contig_length), n = 8)
  tick_step <- diff(tick_positions)[[1]]
  tick_positions <- tick_positions[tick_positions >= 0 & tick_positions <= contig_length - tick_step / 2]
  position_label <- if (contig_length >= 2000) label_number(scale = 1e-3, suffix = " kb") else label_number(suffix = " bp")
  ticks <- tibble(position = tick_positions) |>
    mutate(angle = angle_at(position),
           x = 1.035 * cos(angle), y = 1.035 * sin(angle),
           end_x = 1.075 * cos(angle), end_y = 1.075 * sin(angle),
           label_x = 1.145 * cos(angle), label_y = 1.175 * sin(angle),
           label_justify = case_when(cos(angle) > 0.65 ~ 0, cos(angle) < -0.65 ~ 1, TRUE ~ 0.5),
           label = position_label(position))

  scale_angle <- 0.87 * pi
  ring_labels <- tibble(score = ring_scores) |>
    mutate(x = radius_at(score) * cos(scale_angle),
           y = radius_at(score) * sin(scale_angle),
           label = paste0(format(score, trim = TRUE), "%"))

  ggplot() +
    boundary_layer +
    geom_path(data = rings, aes(x, y, group = score), color = "#CCD5DC", linewidth = 0.27) +
    geom_segment(data = stems, aes(x, y, xend = end_x, yend = end_y, color = stem_color),
                 alpha = 0.58, linewidth = 0.18) +
    geom_point(data = stems, aes(end_x, end_y, color = stem_color), alpha = 0.70, size = 0.34) +
    scale_color_identity() +
    geom_segment(data = ticks, aes(x, y, xend = end_x, yend = end_y),
                 color = slate, linewidth = 0.31) +
    geom_text(data = ticks, aes(label_x, label_y, label = label, hjust = label_justify),
              color = ink, size = 2.55) +
    geom_label(data = ring_labels, aes(x, y, label = label), color = slate, size = 2.25,
               fill = "white", label.padding = unit(0.05, "lines"), linewidth = 0) +
    annotate("text", x = 0, y = 0.055, label = sites$chrom[[1]], color = ink,
             fontface = "bold", size = 4.9) +
    annotate("text", x = 0, y = -0.14, label = "Full-depth mean\nmethylation",
             color = slate, size = 2.55, lineheight = 0.9) +
    coord_fixed(xlim = c(-1.40, 1.40), ylim = c(-1.29, if (boundary_exclude_bp > 0) 1.39 else 1.29),
                expand = FALSE, clip = "off") +
    labs(tag = "A") +
    theme_void(base_family = "sans") +
    theme(plot.tag = element_text(size = 12, face = "bold", color = ink),
          plot.tag.position = c(0.025, 0.985), plot.margin = margin(5, 8, 5, 8))
}

place_coverage_labels <- function(points, y_scale) {
  labels <- points |>
    arrange(retention, exceedance, coverage) |>
    mutate(label_x = pmax(retention, 0.012),
           label_y = exceedance + coalesce(exceedance_uncertainty, 0) + 0.032 * y_scale)
  initial_y <- labels$label_y
  for (i in seq_len(nrow(labels))) {
    previous <- seq_len(i - 1)
    close <- previous[abs(labels$label_x[previous] - labels$label_x[[i]]) < 0.047]
    while (any(abs(labels$label_y[close] - labels$label_y[[i]]) < 0.053 * y_scale)) {
      labels$label_y[[i]] <- labels$label_y[[i]] + 0.057 * y_scale
    }
  }
  mutate(labels, moved = abs(label_x - retention) > 0.005 | label_y > initial_y)
}

make_tradeoff <- function(all_minimum) {
  sizes <- distinct(all_minimum, donors, full_depth_sites)
  if (nrow(sizes) != 1L || sizes$donors[[1]] <= 0 || sizes$full_depth_sites[[1]] <= 0) {
    stop("Expected one positive full-depth donor panel for the trade-off plot")
  }

  minimum <- all_minimum |>
    filter(is.finite(exceedance)) |>
    with_support() |>
    mutate(exceedance_uncertainty = if_else(sparse, 0, coalesce(exceedance_se, 0)))
  uncertainty <- minimum |>
    filter(!sparse, is.finite(retention_se), is.finite(exceedance_se)) |>
    mutate(xlow = pmax(0, retention - retention_se), xhigh = pmin(1, retention + retention_se),
           ylow = pmax(0, exceedance - exceedance_se), yhigh = pmin(1, exceedance + exceedance_se))

  # A constant count per donor implies a changing fraction as sites are removed.
  guide_full <- sizes$donors[[1]] / sizes$full_depth_sites[[1]]
  y_scale <- min(1, max(0.0001, 2.4 * guide_full, minimum$exceedance + minimum$exceedance_uncertainty))
  coverage_labels <- place_coverage_labels(minimum, y_scale)
  guide_top <- max(1.08 * y_scale, coverage_labels$label_y + 0.04 * y_scale)
  paper_guide <- if (score_cutoff == 41.7) "~2 (Himito)" else "2"
  guides <- tibble(count = c(0.5, 1, 1.5, 2),
                   guide_label = c("0.5", "1", "1.5", paper_guide),
                   guide_color = c("#8596A4", "#8596A4", "#8596A4", slate),
                   label_left = c(0.08, 0.18, 0.28, 0.41),
                   label_justify = c(0.5, 0.5, 0.5, 0.1)) |>
    mutate(fraction_at_full_depth = count * guide_full,
           curve_start = fraction_at_full_depth / min(1, guide_top),
           label_x = pmax(curve_start, label_left)) |>
    filter(curve_start <= 1)
  curves <- crossing(guides, step = seq(0, 1, length.out = 301)) |>
    mutate(retention = curve_start + step * (1 - curve_start),
           exceedance = fraction_at_full_depth / retention)
  percent_breaks <- function(limits) {
    values <- breaks_pretty(n = 5)(limits)
    values[values >= 0 & values <= 1]
  }
  p <- ggplot(minimum, aes(retention, exceedance)) +
    geom_line(data = curves, aes(group = count, color = guide_color),
              linetype = "dashed", linewidth = 0.38) +
    geom_segment(data = filter(guides, label_x - curve_start > 0.04),
                 aes(x = curve_start, xend = label_x, color = guide_color,
                     y = guide_top, yend = guide_top + 0.015 * y_scale),
                 linewidth = 0.22, inherit.aes = FALSE) +
    geom_text(data = guides, aes(x = label_x, y = guide_top + 0.047 * y_scale,
                                 label = guide_label, color = guide_color, hjust = label_justify),
              size = 2.23, inherit.aes = FALSE) +
    annotate("text", x = mean(range(guides$label_x)), y = guide_top + 0.10 * y_scale, color = slate,
             label = "Mean high-scoring CpGs per donor", size = 2.23) +
    scale_color_identity() +
    geom_segment(data = filter(coverage_labels, moved),
                 aes(xend = label_x, yend = label_y - 0.009 * y_scale),
                 color = "#8B969C", linewidth = 0.25) +
    geom_errorbar(data = uncertainty, aes(xmin = xlow, xmax = xhigh),
                  orientation = "y", width = 0.013 * y_scale, color = "#66727A", linewidth = 0.34) +
    geom_errorbar(data = uncertainty, aes(ymin = ylow, ymax = yhigh),
                  width = 0.011, color = "#66727A", linewidth = 0.34) +
    geom_point(aes(shape = sparse), color = burnt, size = 1.5, stroke = 0.45) +
    geom_text(data = coverage_labels, aes(x = label_x, y = label_y, label = coverage),
              color = burnt, size = 2.35) +
    support_shapes +
    scale_x_continuous(labels = label_percent(), breaks = seq(0, 1, by = 0.25)) +
    scale_y_continuous(labels = label_percent(), breaks = percent_breaks) +
    coord_cartesian(xlim = c(-0.035, 1.025), ylim = c(-0.024 * y_scale, guide_top + 0.14 * y_scale),
                    expand = FALSE) +
    labs(tag = "B", x = "% CpGs retained",
         y = paste0("% CpGs scoring >", format(score_cutoff, trim = TRUE), "%")) +
    base_theme
  if (!nrow(minimum)) {
    p <- p + annotate("text", x = 0.5, y = 0.25 * y_scale, label = "No scored CpG calls",
                      color = slate, size = 2.8)
  }
  p
}

make_specificity <- function(all_scores, cohort_size) {
  scores <- all_scores |>
    filter(score_cutoff_pct %in% score_values) |>
    mutate(depth_kind = factor(depth_kind, levels = c("Minimum", "Exact")),
           score_label = factor(paste0(score_cutoff_pct, "%"), levels = names(score_colors))) |>
    with_support()
  support <- scores |>
    distinct(depth_kind, coverage, exceedance_donors) |>
    arrange(depth_kind, coverage)
  if (!nrow(support)) {
    return(list(empty_panel("No scored CpG calls") + labs(tag = "C"), NULL))
  }
  if (anyDuplicated(select(support, depth_kind, coverage))) {
    stop("Donor support must be shared across score cutoffs")
  }
  supported_depths <- support$coverage[support$exceedance_donors > 0]
  last_depth <- max(c(min(support$coverage), supported_depths))
  observed_extent <- c(min(support$coverage), last_depth)
  support <- filter(support, coverage <= last_depth)
  scores <- filter(scores, coverage <= last_depth)
  step <- max(1, round(diff(observed_extent) / 4))
  coverage_breaks <- seq(observed_extent[[1]], observed_extent[[2]], by = step)
  x_bounds <- observed_extent + c(-0.55, 0.55)
  coverage_axis <- scale_x_continuous(breaks = coverage_breaks, limits = x_bounds, expand = expansion(0))
  score_lines <- scores |>
    filter(!sparse, is.finite(specificity)) |>
    filter(n_distinct(coverage) > 1L, .by = c(depth_kind, score_label))
  b <- ggplot(scores, aes(coverage, specificity, color = score_label)) +
    geom_line(data = score_lines, linewidth = 0.52) +
    geom_point(data = filter(scores, is.finite(specificity)), aes(shape = sparse),
               size = 1.0, stroke = 0.35, show.legend = FALSE) +
    facet_wrap(vars(depth_kind), nrow = 1, scales = "free_y", drop = FALSE) +
    coverage_axis +
    scale_y_continuous(labels = label_percent(), breaks = breaks_pretty(n = 3)) +
    scale_color_manual("Score cutoff", values = score_colors, drop = FALSE) +
    support_shapes +
    labs(tag = "C", x = NULL, y = "Apparent specificity") +
    base_theme + theme(
      strip.text = element_text(face = "bold", size = 7.3, margin = margin(b = 3)),
      panel.spacing = unit(3, "mm"),
      axis.text.y = element_text(size = 6.8),
      legend.key.width = unit(2.75, "mm"), legend.spacing.x = unit(0.65, "mm"),
      axis.text.x = element_blank(), axis.ticks.x = element_blank(),
      plot.margin = margin(12, 8, 0, 22)
    )
  support_lines <- filter(support, n_distinct(coverage) > 1L, .by = depth_kind)
  donor_plot <- ggplot(support, aes(coverage, exceedance_donors)) +
    geom_line(data = support_lines, color = slate, linewidth = 0.55) +
    geom_point(color = slate, size = 1.2) +
    facet_wrap(vars(depth_kind), nrow = 1, drop = FALSE) +
    coverage_axis +
    scale_y_continuous(breaks = breaks_pretty(n = 3), limits = c(0, cohort_size),
                       expand = expansion(mult = 0.04)) +
    labs(x = "Observed coverage (reads)", y = "Donors with a\nscored CpG") +
    base_theme +
    theme(strip.text = element_blank(), strip.background = element_blank(),
          panel.spacing = unit(3, "mm"), legend.position = "none",
          plot.margin = margin(4, 8, 5, 22))
  list(b, donor_plot)
}

make_achieved <- function(coverage, rates) {
  depth_columns <- c("median_depth_center", "mean_depth_center")
  available <- coverage |>
    filter(cohort == "available") |>
    pivot_longer(all_of(depth_columns), names_to = "depth_measure", values_to = "achieved_depth") |>
    filter(is.finite(achieved_depth)) |>
    mutate(depth_measure = factor(depth_measure, levels = depth_columns,
                                 labels = c("Median CpG coverage per draw", "Mean CpG coverage per draw")))
  if (!nrow(available)) {
    return(list(empty_panel("No scored CpG calls for achieved coverage"), NULL))
  }
  score_curves <- rates |>
    filter(cohort == "available", is.finite(specificity), score_cutoff_pct %in% score_values) |>
    inner_join(select(available, target_depth, depth_measure, achieved_depth), by = "target_depth",
               relationship = "many-to-many") |>
    mutate(score_label = factor(paste0(score_cutoff_pct, "%"), levels = names(score_colors))) |>
    arrange(depth_measure, score_cutoff_pct, target_depth)
  support <- available |>
    transmute(depth_measure, achieved_depth, target_depth, `CpGs retained` = retention,
              `Donors with calls` = donors / reference_donors) |>
    pivot_longer(c(`CpGs retained`, `Donors with calls`), names_to = "measure", values_to = "fraction") |>
    arrange(depth_measure, measure, target_depth)
  x_bounds <- range(available$achieved_depth) + c(-0.35, 0.35)
  achieved_axis <- scale_x_continuous(limits = x_bounds, breaks = breaks_pretty(n = 5))
  p <- ggplot(score_curves, aes(achieved_depth, specificity, color = score_label, group = score_label)) +
    geom_path(linewidth = 0.55) +
    geom_point(size = 1.25) +
    facet_wrap(vars(depth_measure), nrow = 1) +
    achieved_axis +
    scale_y_continuous(labels = label_percent(), breaks = breaks_pretty(n = 4)) +
    scale_color_manual("Score cutoff", values = score_colors, drop = FALSE) +
    labs(x = NULL, y = "Apparent specificity") +
    base_theme +
    theme(strip.text = element_text(face = "bold"), axis.text.x = element_blank(),
          axis.ticks.x = element_blank())
  donor_plot <- ggplot(support, aes(achieved_depth, fraction, color = measure, group = measure)) +
    geom_path(linewidth = 0.55) +
    geom_point(size = 1.25) +
    facet_wrap(vars(depth_measure), nrow = 1) +
    achieved_axis +
    scale_y_continuous(labels = label_percent(), limits = c(0, 1), breaks = breaks_pretty(n = 4)) +
    scale_color_manual(NULL, values = c("CpGs retained" = burnt, "Donors with calls" = slate)) +
    labs(x = "Typical achieved CpG coverage (reads)", y = "Retention / donor support") +
    base_theme +
    theme(strip.text = element_blank(), legend.position = "bottom")
  list(p, donor_plot)
}

paired_grobs <- function(plots) {
  grobs <- lapply(Filter(Negate(is.null), plots), ggplotGrob)
  if (length(grobs) == 2L) {
    grobs[[1]]$widths <- grobs[[2]]$widths <- unit.pmax(grobs[[1]]$widths, grobs[[2]]$widths)
  }
  grobs
}

draw_stack <- function(grobs, sizes) {
  pushViewport(viewport(layout = grid.layout(length(grobs), 1,
    heights = unit(sizes[seq_along(grobs)], "null"))))
  for (index in seq_along(grobs)) {
    grid.draw(editGrob(grobs[[index]], vp = viewport(layout.pos.row = index, layout.pos.col = 1)))
  }
  popViewport()
}

write_pdf <- function(name, width, height, draw) {
  grDevices::pdf(file.path(output_dir, name), width = width / 25.4, height = height / 25.4,
                 paper = "special", family = "Helvetica", useDingbats = FALSE)
  on.exit(invisible(dev.off()))
  grid.newpage()
  draw()
}

minimum <- read_output("panel_a.tsv")
contig <- make_circos(read_output("full_depth_sites.tsv"))
tradeoff <- make_tradeoff(minimum)
specificity <- make_specificity(read_output("panel_b.tsv"), unique(minimum$donors)[[1]])
achieved <- make_achieved(read_output("arm_coverage.tsv"), read_output("arm_specificity.tsv"))

grDevices::pdf(file = NULL)
specificity_grobs <- paired_grobs(specificity)
achieved_grobs <- paired_grobs(achieved)
invisible(dev.off())

draw_composite <- function() {
  pushViewport(viewport(layout = grid.layout(1, 3, widths = unit(c(0.90, 1, 1.30), "null"))))
  pushViewport(viewport(layout.pos.col = 1))
  print(contig + labs(tag = NULL), vp = viewport())
  grid.text("A", x = unit(8.2, "mm"), y = unit(1, "npc") - unit(5.5, "mm"),
            just = c("left", "centre"), gp = gpar(fontsize = 12, fontface = "bold", col = ink))
  popViewport()
  print(tradeoff, vp = viewport(layout.pos.col = 2))
  pushViewport(viewport(layout.pos.col = 3))
  draw_stack(specificity_grobs, c(1, 0.40))
  popViewport(2)
}

write_pdf("coverage_calibration.pdf", 240, 89, draw_composite)
grDevices::png(file.path(output_dir, "coverage_calibration.png"), width = 240, height = 89,
               units = "mm", res = 280, bg = "white", type = "cairo")
grid.newpage()
draw_composite()
invisible(dev.off())

write_pdf("methylation_circos.pdf", 104, 101, function() print(contig, newpage = FALSE))
write_pdf("retention_tradeoff.pdf", 94, 101, function() print(tradeoff, newpage = FALSE))
write_pdf("specificity.pdf", 99, 101, function() draw_stack(specificity_grobs, c(1, 0.40)))
write_pdf("achieved_depth.pdf", 183, 124, function() draw_stack(achieved_grobs, c(1.25, 1)))
