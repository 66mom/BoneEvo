#!/usr/bin/env Rscript
# Academic Figure Skill Asset Confirmation (verified against assets/figures/)
# Figures 5-6: forest, patient distribution, permutation, and paired-comparison panels
#   -> PairedBoxScatter, BarComparison, and BarAblation
#   -> param inherit (production scripts have incompatible input structures).
# RULE: no panel is marked native run; all panels use the restrained production
#       palette, compact typography, direct labels, and paired PDF/PNG export.

# Academic Figure Skill Typography Baseline — COPY VERBATIM, place at TOP of script
library(ggplot2)
theme_cns <- theme_bw(base_size = 8, base_family = "Arial") +
  theme(
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7, color = "#333333"),
    legend.title = element_text(size = 8, face = "bold"),
    legend.text = element_text(size = 7),
    strip.text = element_text(size = 8, face = "bold"),
    panel.grid = element_blank(),
    legend.background = element_blank(),
    legend.key = element_blank()
  )

# Academic Figure Skill Nature/Cell/Science Color Palette -- COPY VERBATIM
categorical <- c("#2166AC", "#B2182B", "#1B7837", "#F1A340", "#762A83", "#666666")
categorical_extended <- c(
  "#2166AC", "#B2182B", "#1B7837", "#F1A340", "#762A83", "#666666",
  "#4393C3", "#D6604D", "#5AAE61", "#B35806", "#9970AB", "#999999"
)
diverging  <- c("#2166AC", "#F7F7F7", "#B2182B")
sequential <- c("#F7FBFF", "#6BAED6", "#08306B")
accent_red <- "#B2182B"
grey       <- "#999999"
black      <- "#222222"

# Academic Figure Skill Export Baseline — COPY VERBATIM
save_cns_figure <- function(plot, filename, width_mm = 183, height_mm = NULL) {
  ggsave(paste0(filename, ".pdf"), plot, device = cairo_pdf,
         width = width_mm, height = height_mm, units = "mm", dpi = 300)
  png(paste0(filename, ".png"), width = width_mm, height = height_mm,
      units = "mm", res = 300, type = "cairo")
  print(plot)
  dev.off()
}

# Local macOS adaptation: Quartz embeds Arial and records the requested raster size.
save_cns_figure_quartz <- function(plot, filename, width_mm = 183, height_mm = NULL) {
  quartz(type = "pdf", file = paste0(filename, ".pdf"),
         width = width_mm / 25.4, height = height_mm / 25.4,
         family = "Arial")
  print(plot)
  dev.off()
  ggsave(paste0(filename, ".png"), plot, device = "png",
         width = width_mm, height = height_mm, units = "mm",
         dpi = 300, bg = "white")
}

suppressPackageStartupMessages(library(patchwork))

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) normalizePath(args[[1]]) else normalizePath(getwd())
tables <- file.path(root, "results", "tables")
figures <- file.path(root, "results", "figures", "cp07r_corrective")
dir.create(figures, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(name) {
  read.delim(file.path(tables, name), check.names = FALSE, stringsAsFactors = FALSE)
}

compact_theme <- theme_cns +
  theme(
    panel.border = element_blank(),
    axis.line = element_line(linewidth = 0.35, color = black),
    plot.title = element_text(size = 8, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 7, color = "#555555"),
    plot.caption = element_text(size = 6.5, color = "#555555", hjust = 0),
    plot.margin = margin(4, 5, 4, 5),
    legend.position = "bottom"
  )

point <- read_tsv("cp07r_corrected_point_estimate.tsv")
patient <- read_tsv("cp07r_corrected_patient_summary.tsv")
pred <- read_tsv("cp07r_corrected_patient_predictions.tsv.gz")
sens <- read_tsv("cp07r_corrected_sensitivity_summary.tsv")
fixed <- read_tsv("cp07r_corrected_permutations_fixed_universe.tsv.gz")
complete <- read_tsv("cp07r_corrected_permutations_complete_pipeline.tsv.gz")
historical <- read_tsv("cp07_post_gate_mode_summary.tsv")

historical_primary <- historical[historical$mode == "primary", ]
effect <- data.frame(
  analysis = factor(c("Historical", "Corrected"), levels = c("Corrected", "Historical")),
  delta = c(historical_primary$delta_mae, point$delta_mae),
  low = c(0.0005231949391311579, point$bootstrap_ci_lower),
  high = c(0.002453358781102415, point$bootstrap_ci_upper)
)
p5a <- ggplot(effect, aes(x = delta, y = analysis, color = analysis, shape = analysis)) +
  geom_vline(xintercept = 0, color = black, linetype = 2, linewidth = 0.4) +
  geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", width = 0.18, linewidth = 0.5) +
  geom_point(size = 2.5) +
  scale_color_manual(values = c("Historical" = grey, "Corrected" = categorical[1])) +
  scale_shape_manual(values = c("Historical" = 17, "Corrected" = 16)) +
  labs(title = "Estimated error reduction", subtitle = "Point estimate and 95% patient-bootstrap interval",
       x = "Baseline minus extended MAE", y = NULL) +
  compact_theme + theme(legend.position = "none")

patient <- patient[order(patient$delta_mae), ]
patient$rank <- seq_len(nrow(patient))
p5b <- ggplot(patient, aes(x = rank, y = delta_mae, color = delta_mae > 0, shape = delta_mae > 0)) +
  geom_hline(yintercept = 0, color = black, linewidth = 0.4) +
  geom_segment(aes(xend = rank, y = 0, yend = delta_mae), linewidth = 0.32, alpha = 0.75) +
  geom_point(size = 1.6) +
  scale_color_manual(values = c("TRUE" = categorical[1], "FALSE" = accent_red)) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 17)) +
  labs(title = "Patient-level changes", subtitle = "39 lower error; 26 higher or unchanged",
       x = "Patients ordered by change", y = "Baseline minus extended MAE") +
  compact_theme + theme(legend.position = "none")

nulls <- rbind(
  data.frame(null = "Fixed universe", delta = fixed$delta_mae),
  data.frame(null = "Complete pipeline", delta = complete$delta_mae)
)
nulls$null <- factor(nulls$null, levels = c("Fixed universe", "Complete pipeline"))
nulls_display <- do.call(rbind, lapply(split(nulls, nulls$null), function(x) {
  limits <- unname(quantile(x$delta, probs = c(0.01, 0.99), na.rm = TRUE))
  x[x$delta >= limits[1] & x$delta <= limits[2], , drop = FALSE]
}))
p5c <- ggplot(nulls_display, aes(x = delta, fill = null)) +
  geom_histogram(bins = 32, color = "white", linewidth = 0.12) +
  geom_vline(xintercept = point$delta_mae, color = accent_red, linewidth = 0.6) +
  facet_wrap(~null, ncol = 1, scales = "free") +
  scale_fill_manual(values = c("Fixed universe" = categorical[1], "Complete pipeline" = categorical[4])) +
  labs(title = "Patient-profile permutations", subtitle = "Middle 98% shown; red line: corrected estimate",
       x = "Null error reduction", y = "Permutations") +
  compact_theme + theme(legend.position = "none")

figure5 <- (p5a | p5b) / p5c +
  plot_layout(heights = c(1, 1.1)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial")))
save_cns_figure_quartz(figure5, file.path(figures, "figure_5"), height_mm = 122)

labels <- c(
  "WITHOUT_PATIENT_GENE_VARIANT_COUNT_CONTROL" = "No variant-count control",
  "WITHOUT_DIRECT_CNA_REENTRY" = "No direct CNA feature",
  "REMOVE_TP53_RB1" = "Remove TP53/RB1",
  "FORWARD_ONLY_EVO2" = "Forward only",
  "REVERSE_COMPLEMENT_ONLY_EVO2" = "Reverse complement only",
  "STRAND_CONCORDANT_ONLY" = "Strand-concordant only"
)
sens$label <- labels[sens$mode]
sens$positive <- sens$delta_mae > 0
p6a <- ggplot(sens, aes(x = delta_mae, y = reorder(label, delta_mae), color = positive, shape = positive)) +
  geom_vline(xintercept = 0, color = black, linetype = 2, linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = delta_mae, yend = reorder(label, delta_mae)), linewidth = 0.45) +
  geom_point(size = 2.3) +
  scale_color_manual(values = c("TRUE" = categorical[1], "FALSE" = accent_red)) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 17)) +
  labs(title = "Corrected sensitivity estimates", x = "Baseline minus extended MAE", y = NULL) +
  compact_theme + theme(legend.position = "none")

mode_map <- c(
  "primary" = "Primary",
  "remove_tp53_rb1" = "No TP53/RB1",
  "forward_only_evo2" = "Forward",
  "reverse_complement_only_evo2" = "Reverse comp.",
  "strand_concordant_only" = "Concordant"
)
corrected_map <- c(
  "Primary" = point$delta_mae,
  "No TP53/RB1" = sens$delta_mae[sens$mode == "REMOVE_TP53_RB1"],
  "Forward" = sens$delta_mae[sens$mode == "FORWARD_ONLY_EVO2"],
  "Reverse comp." = sens$delta_mae[sens$mode == "REVERSE_COMPLEMENT_ONLY_EVO2"],
  "Concordant" = sens$delta_mae[sens$mode == "STRAND_CONCORDANT_ONLY"]
)
hist_cmp <- historical[historical$mode %in% names(mode_map), ]
comparison <- rbind(
  data.frame(mode = unname(mode_map[hist_cmp$mode]), analysis = "Historical", delta = hist_cmp$delta_mae),
  data.frame(mode = names(corrected_map), analysis = "Corrected", delta = unname(corrected_map))
)
comparison$analysis <- factor(comparison$analysis, levels = c("Historical", "Corrected"))
p6b <- ggplot(comparison, aes(x = analysis, y = delta, group = mode, color = mode, shape = mode)) +
  geom_hline(yintercept = 0, color = black, linetype = 2, linewidth = 0.4) +
  geom_line(linewidth = 0.45, alpha = 0.75) +
  geom_point(size = 2) +
  scale_color_manual(values = setNames(categorical[1:5], names(corrected_map))) +
  scale_shape_manual(values = setNames(c(16, 17, 15, 18, 8), names(corrected_map))) +
  labs(title = "Effect of the correction", x = NULL, y = "Baseline minus extended MAE",
       color = NULL, shape = NULL) + compact_theme +
  guides(color = guide_legend(nrow = 2, byrow = TRUE),
         shape = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(axis.text.x = element_text(face = "bold"), legend.box = "vertical",
        legend.text = element_text(size = 5.8), legend.key.width = unit(6, "mm"))

patient_features <- aggregate(
  cbind(log1p_patient_gene_variant_count, paired = rep(1, nrow(pred))) ~ patient_id,
  data = pred,
  FUN = mean
)
names(patient_features)[2:3] <- c("mean_log_variant_count", "mean_indicator")
patient_rows <- aggregate(gene_entrez_id ~ patient_id, data = pred, FUN = length)
names(patient_rows)[2] <- "rows"
patient_features <- merge(patient_features[, c("patient_id", "mean_log_variant_count")], patient_rows, by = "patient_id")
patient_features <- merge(patient_features, patient[, c("patient_id", "delta_mae")], by = "patient_id")
p6c <- ggplot(patient_features, aes(x = mean_log_variant_count, y = delta_mae, size = rows)) +
  geom_hline(yintercept = 0, color = black, linetype = 2, linewidth = 0.4) +
  geom_point(shape = 21, fill = categorical[1], color = black, alpha = 0.72, stroke = 0.3) +
  geom_smooth(method = "lm", se = FALSE, color = accent_red, linewidth = 0.55) +
  scale_size_continuous(range = c(1.3, 4.2), breaks = c(10, 50, 100)) +
  labs(title = "Patient heterogeneity", subtitle = "Point size: evaluated patient-gene records",
       x = "Mean log(1 + eligible variants per gene)", y = "Baseline minus extended MAE", size = "Records") +
  compact_theme

figure6 <- (p6a | p6b) / p6c +
  plot_layout(heights = c(1.1, 1)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial")))
save_cns_figure_quartz(figure6, file.path(figures, "figure_6"), height_mm = 124)

message("Rendered CP07-R corrective Figures 5 and 6 to: ", figures)
