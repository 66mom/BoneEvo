#!/usr/bin/env Rscript
# Academic Figure Skill Asset Confirmation (verified against assets/figures/)
# Figures 1-6: mixed workflow, violin, scatter, forest, histogram, and card panels
#   -> SankeyDiagram, BarComposition, GroupedViolin, Violin, CorrelationMatrix,
#      BarComparison, BarCategorical, PairedBoxScatter, and BarAblation
#   -> param inherit (production scripts have incompatible input structures).
# RULE: no panel is marked native run; all panels below retain the production assets'
#       restrained palette, compact typography, direct labels, and paired export.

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

# Local macOS device adaptation: this R build advertises Cairo but its X11-linked
# Cairo DLL is unavailable. Quartz embeds the requested Arial TrueType font in PDF
# and produces the required 300-dpi PNG without changing plot semantics.
save_cns_figure_quartz <- function(plot, filename, width_mm = 183, height_mm = NULL) {
  quartz(type = "pdf", file = paste0(filename, ".pdf"),
         width = width_mm / 25.4, height = height_mm / 25.4,
         family = "Arial")
  print(plot)
  dev.off()
  png(paste0(filename, ".png"), width = width_mm, height = height_mm,
      units = "mm", res = 300, type = "quartz")
  print(plot)
  dev.off()
}

suppressPackageStartupMessages(library(patchwork))

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) normalizePath(args[[1]]) else normalizePath(getwd())
source_root <- file.path(root, "results/figures/cp07_resource_pivot/source_data")
figure_root <- file.path(root, "results/figures/cp07_resource_pivot")
dir.create(figure_root, recursive = TRUE, showWarnings = FALSE)

read_source <- function(name) {
  read.delim(file.path(source_root, name), check.names = FALSE, stringsAsFactors = FALSE)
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

empty_card <- function(title, body, fill = "#F7F7F7", border = grey,
                       body_size = 2.45) {
  ggplot() +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
             fill = fill, color = border, linewidth = 0.5) +
    annotate("text", x = 0.04, y = 0.84, label = title, hjust = 0,
             vjust = 1, family = "Arial", fontface = "bold", size = 3.1,
             color = black) +
    annotate("text", x = 0.04, y = 0.68, label = body, hjust = 0,
             vjust = 1, family = "Arial", size = body_size, lineheight = 1.15,
             color = "#333333") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
    theme_void(base_family = "Arial")
}

# Figure 1: open-only workflow and governance
f1_workflow <- read_source("figure1_workflow.tsv")
f1_modalities <- read_source("figure1_modalities.tsv")
f1_workflow$stage_display <- gsub("Evo2", "Evo 2", f1_workflow$stage, fixed = TRUE)
f1_workflow$y <- rev(seq_len(nrow(f1_workflow)))
status_colors <- c(
  "OPEN_ONLY" = categorical[1], "COMPLETE" = categorical[3], "FROZEN" = categorical[5],
  "FAIL_GATE_C" = accent_red, "RESOURCE_BENCHMARK_PIVOT" = categorical[4]
)
p1a <- ggplot(f1_workflow, aes(x = 1, y = y)) +
  annotate("segment", x = 1, xend = 1, y = min(f1_workflow$y),
           yend = max(f1_workflow$y), color = grey, linewidth = 0.6) +
  geom_point(aes(color = status), size = 4.2) +
  geom_text(aes(x = 1.08, label = stage_display), hjust = 0, fontface = "bold", size = 2.7) +
  geom_text(aes(x = 1.08, label = paste0(count, " ", unit), y = y - 0.24),
            hjust = 0, size = 2.25, color = "#555555") +
  scale_color_manual(values = status_colors) +
  coord_cartesian(xlim = c(0.9, 2.15), clip = "off") +
  labs(title = "Frozen open-only workflow", color = "Status") +
  theme_void(base_family = "Arial") +
  theme(plot.title = element_text(size = 8, face = "bold"),
        legend.position = "none", legend.text = element_text(size = 6.5),
        legend.title = element_text(size = 7, face = "bold"))
p1b <- ggplot(f1_modalities, aes(x = reorder(modality, variants), y = variants, fill = modality)) +
  geom_col(width = 0.62, color = black, linewidth = 0.25) +
  geom_text(aes(label = variants), hjust = -0.15, size = 2.6) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c("SNV" = categorical[1], "non-SNV" = categorical[4])) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = "Scored variant resource", x = NULL, y = "Unique variants") +
  compact_theme + theme(legend.position = "none")
p1c <- empty_card(
  "Exact denominator audit",
  "4,091 admitted - 2 explicit exclusions\n= 4,089 accepted unique variants\n3,900 SNVs + 189 non-SNVs",
  fill = "#F7FBFF", border = categorical[1]
)
p1d <- empty_card(
  "Governance outcome",
  "FAIL_GATE_C\nCandidate lock: not authorized\nWet-lab escalation: not authorized\nEndpoint and thresholds: unchanged",
  fill = "#FFF5F5", border = accent_red
)
p1e <- empty_card(
  "Data and analysis boundary",
  "Public source: TARGET-OS open data\nResource unit: unique variant\nCP07 unit: patient-gene pair (65; 2,173)\nCheckpoints: CP05.5/5B -> CP06 -> CP07\nRelease: resource benchmark only",
  fill = "#FFF9EE", border = categorical[4], body_size = 2.25
)
figure1 <- (p1a | (p1b / p1c / p1d / p1e)) +
  plot_layout(widths = c(1.35, 1)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial")))
save_cns_figure_quartz(figure1, file.path(figure_root, "figure_1"), height_mm = 145)

# Figure 2: scoring validity and score landscape
f2_controls <- read_source("figure2_brca1_controls.tsv")
f2_landscape <- read_source("figure2_score_landscape.tsv")
f2_repeat <- read_source("figure2_repeat_concordance.tsv")
f2_landscape$event_class <- factor(f2_landscape$event_class, levels = c("SNV", "DEL", "INS", "MNV"))
p2a <- ggplot(f2_controls, aes(x = group, y = mean_delta, fill = group)) +
  geom_violin(trim = FALSE, width = 0.8, alpha = 0.7, color = NA) +
  geom_boxplot(width = 0.2, outlier.shape = NA, linewidth = 0.35, fill = "white") +
  geom_hline(yintercept = 0, linetype = 2, color = grey) +
  scale_fill_manual(values = categorical_extended) +
  labs(title = "BRCA1 control separation", x = NULL, y = "Mean ΔLL") +
  compact_theme + theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none")
p2b <- ggplot(f2_landscape, aes(x = event_class, y = disruption_score, fill = event_class)) +
  geom_violin(data = subset(f2_landscape, event_class != "MNV"),
              trim = TRUE, alpha = 0.65, color = NA) +
  geom_boxplot(width = 0.18, outlier.shape = NA, linewidth = 0.3, fill = "white") +
  geom_hline(yintercept = 0, linetype = 2, color = grey) +
  scale_fill_manual(values = c("SNV" = categorical[1], "DEL" = categorical[4],
                               "INS" = categorical[5], "MNV" = grey)) +
  coord_cartesian(ylim = quantile(f2_landscape$disruption_score, c(0.01, 0.99), na.rm = TRUE)) +
  labs(title = "Pooled score landscape", x = NULL, y = "Evo 2 disruption score") +
  compact_theme + theme(legend.position = "none")
p2c <- ggplot(f2_landscape, aes(x = delta_fwd, y = delta_rc, color = sign_discordant)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = grey) +
  geom_vline(xintercept = 0, linewidth = 0.3, color = grey) +
  geom_point(size = 0.75, alpha = 0.45) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = black, linewidth = 0.35) +
  scale_color_manual(values = c("false" = categorical[1], "true" = accent_red)) +
  labs(title = "Forward / reverse-complement", x = "Forward ΔLL", y = "Reverse-complement ΔLL", color = "Sign discordant") +
  compact_theme + theme(legend.position = "none")
repeat_long <- data.frame(
  metric = c("forward", "reverse", "mean", "manual–canonical"),
  maximum = c(
    max(f2_repeat$abs_diff_existing_manual_delta_fwd),
    max(f2_repeat$abs_diff_existing_manual_delta_rc),
    max(f2_repeat$abs_diff_existing_manual_mean_delta),
    max(f2_repeat$abs_diff_manual_canonical_mean_delta)
  )
)
p2d <- ggplot(repeat_long, aes(x = reorder(metric, maximum), y = maximum, fill = metric)) +
  geom_col(width = 0.62, color = black, linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.1e", maximum)), hjust = -0.08, size = 2.2) +
  coord_flip() +
  scale_fill_manual(values = categorical_extended) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(title = "Deterministic rescoring", subtitle = "Maximum absolute difference (n = 100)", x = NULL, y = "Absolute difference") +
  compact_theme + theme(legend.position = "none", axis.text.x = element_blank(), axis.ticks.x = element_blank())
composition <- as.data.frame(table(f2_landscape$consequence_group), stringsAsFactors = FALSE)
names(composition) <- c("consequence_group", "n")
composition$consequence_label <- gsub("_", " ", composition$consequence_group)
p2e <- ggplot(composition,
              aes(x = reorder(consequence_label, n), y = n, fill = consequence_group)) +
  geom_col(width = 0.62, color = black, linewidth = 0.2) +
  coord_flip() +
  scale_fill_manual(values = rep(categorical_extended, length.out = nrow(composition))) +
  labs(title = "Variant / consequence classes", x = NULL,
       y = "Unique variants") +
  compact_theme + theme(legend.position = "none")
p2f <- empty_card(
  "Interpretation boundary",
  "non-SNVs: 8,192-nt equal-length contexts\nWT/ALT edge-adjusted; exact RC pairs\nDEL/INS/MNV; frozen consequence groups\nScore: ALT-WT sequence-likelihood shift\nNot pathogenicity, causality, or actionability.",
  body_size = 1.90
)
figure2 <- ((p2a | p2b | p2c) / (p2d | p2e | p2f)) +
  plot_layout(heights = c(1.05, 0.9)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial")))
save_cns_figure_quartz(figure2, file.path(figure_root, "figure_2"), height_mm = 130)

# Figure 3: comparator benchmark
f3_cov <- read_source("figure3_coverage.tsv")
f3_cor <- read_source("figure3_correlations.tsv")
f3_top <- read_source("figure3_topk.tsv")
f3_display_predictors <- c("cadd_phred", "phylop", "alphamissense", "sift_damage", "polyphen")
f3_pretty <- c(
  "cadd_phred" = "CADD PHRED", "phylop" = "phyloP",
  "alphamissense" = "AlphaMissense", "sift_damage" = "SIFT damage",
  "polyphen" = "PolyPhen-2"
)
f3_coverage_pretty <- c(
  "recurrence_patient" = "Recurrence (patients)",
  "recurrence_sample" = "Recurrence (samples)",
  "consequence" = "Consequence", "cadd" = "CADD PHRED",
  "alphamissense" = "AlphaMissense", "phylop" = "phyloP",
  "sift" = "SIFT", "polyphen" = "PolyPhen-2", "spliceai" = "SpliceAI"
)
f3_cov$predictor_label <- unname(f3_coverage_pretty[f3_cov$predictor])
p3a <- ggplot(f3_cov, aes(x = reorder(predictor_label, coverage_fraction), y = coverage_fraction, fill = predictor)) +
  geom_col(width = 0.62, color = black, linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.1f%%", 100 * coverage_fraction)), hjust = -0.08, size = 2.2) +
  coord_flip(clip = "off") +
  scale_y_continuous(limits = c(0, 1.12), breaks = c(0, 0.5, 1), labels = scales::label_percent()) +
  scale_fill_manual(values = rep(categorical_extended, length.out = nrow(f3_cov))) +
  labs(title = "Overall predictor coverage", x = NULL, y = "Coverage") +
  compact_theme + theme(legend.position = "none")
f3_cor_plot <- f3_cor[f3_cor$predictor %in% f3_display_predictors, ]
f3_cor_plot$predictor_label <- sprintf("%s  (n = %s)",
                                       f3_pretty[f3_cor_plot$predictor],
                                       format(f3_cor_plot$common_n, big.mark = ","))
p3b <- ggplot(f3_cor_plot, aes(x = point_spearman_rho, y = reorder(predictor_label, point_spearman_rho))) +
  geom_vline(xintercept = 0, color = grey, linewidth = 0.35) +
  geom_errorbar(aes(xmin = gene_block_ci_low, xmax = gene_block_ci_high),
                orientation = "y", width = 0.2, linewidth = 0.45,
                color = categorical[1]) +
  geom_point(size = 2.2, color = categorical[1]) +
  labs(title = "Symmetric within-class rank agreement",
       subtitle = "Class-aligned pooled Spearman ρ\nGene-block 95% bootstrap CI",
       x = "Spearman ρ", y = NULL) +
  compact_theme
f3_top_plot <- f3_top[f3_top$predictor %in% f3_display_predictors, ]
f3_top_plot$predictor_label <- f3_pretty[f3_top_plot$predictor]
f3_top_plot$fraction_label <- factor(
  ifelse(f3_top_plot$fraction == 0.05, "Top 5%", "Top 10%"),
  levels = c("Top 5%", "Top 10%")
)
p3c <- ggplot(f3_top_plot, aes(y = reorder(predictor_label, observed_deterministic_jaccard))) +
  geom_errorbar(aes(xmin = null_jaccard_ci_low, xmax = null_jaccard_ci_high),
                orientation = "y", width = 0.18, color = grey, linewidth = 0.45) +
  geom_point(aes(x = null_jaccard_median, color = "Matched-null median"),
             shape = 18, size = 2.0) +
  geom_point(aes(x = observed_deterministic_jaccard, color = "Observed"),
             shape = 16, size = 2.0) +
  facet_wrap(~fraction_label, ncol = 2) +
  scale_x_continuous(breaks = c(0, 0.1, 0.2)) +
  scale_color_manual(values = c("Observed" = categorical[1], "Matched-null median" = grey)) +
  labs(title = "Top-ranked overlap",
       subtitle = "Observed Jaccard and length/class-matched null 95% interval",
       x = "Jaccard", y = NULL, color = NULL) +
  compact_theme + theme(panel.spacing.x = grid::unit(8, "pt"))
am <- f3_cov[f3_cov$predictor == "alphamissense", ]
p3d <- empty_card(
  "Coverage is part of validity",
  sprintf("AlphaMissense scored %d of %d\neligible rows (%.1f%% coverage).\nSpliceAI: 0 scored in the\nfrozen scope.", am$scored_n, am$eligible_n, 100 * am$coverage_fraction),
  fill = "#F7FBFF", border = categorical[1]
)
p3e <- empty_card(
  "Comparator interpretation",
  "Agreement is strongest for protein-impact\npredictors; recurrence is near zero.\nTop-k enrichment is descriptive and\ndoes not validate individual variants."
)
p3de <- empty_card(
  "Denominator and interpretation",
  sprintf("SNV flow: 3,900 accepted - 107 splice SNVs\n= 3,793 primary non-splice SNVs.\n\nAlphaMissense: %d/%d (%.1f%%); SpliceAI: 0.\nMain display: CADD, phyloP, AlphaMissense,\nSIFT, and PolyPhen-2. Consequence n=28\nis omitted; overlap is descriptive.",
          am$scored_n, am$eligible_n, 100 * am$coverage_fraction),
  fill = "#F7FBFF", border = categorical[1], body_size = 2.05
)
figure3_bottom <- (p3c | p3de) + plot_layout(widths = c(1.35, 1))
figure3 <- (p3a | p3b) / figure3_bottom +
  plot_layout(heights = c(1.1, 1)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial")))
save_cns_figure_quartz(figure3, file.path(figure_root, "figure_3"), height_mm = 135)

# Figure 4: discordance resource
f4_unique <- read_source("figure4_discordant_unique.tsv")
f4_direction <- read_source("figure4_direction_records.tsv")
direction_counts <- as.data.frame(table(f4_direction$direction), stringsAsFactors = FALSE)
names(direction_counts) <- c("direction", "n")
direction_counts$label <- ifelse(direction_counts$direction == "EVO2_HIGH_COMPARATOR_LOW",
                                 "Evo 2\nhigh", "Comparator\nhigh")
p4a <- ggplot(direction_counts, aes(x = label, y = n, fill = direction)) +
  geom_col(width = 0.6, color = black, linewidth = 0.25) +
  geom_text(aes(label = n), vjust = -0.35, size = 2.7) +
  scale_fill_manual(values = c("EVO2_HIGH_COMPARATOR_LOW" = categorical[1], "COMPARATOR_HIGH_EVO2_LOW" = categorical[4])) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Symmetric discordance directions", x = NULL, y = "Direction records") +
  compact_theme + theme(legend.position = "none")
predictor_counts <- as.data.frame(table(f4_direction$predictor), stringsAsFactors = FALSE)
names(predictor_counts) <- c("predictor", "n")
f4_predictor_pretty <- c(
  "cadd_phred" = "CADD PHRED", "phylop" = "phyloP",
  "alphamissense" = "AlphaMissense", "sift_damage" = "SIFT damage",
  "polyphen" = "PolyPhen-2"
)
predictor_counts$predictor_label <- unname(f4_predictor_pretty[predictor_counts$predictor])
p4b <- ggplot(predictor_counts, aes(x = reorder(predictor_label, n), y = n, fill = predictor)) +
  geom_col(width = 0.62, color = black, linewidth = 0.2) + coord_flip() +
  scale_fill_manual(values = rep(categorical_extended, length.out = nrow(predictor_counts))) +
  labs(title = "Comparator sources", x = NULL, y = "Direction records") + compact_theme + theme(legend.position = "none")
class_counts <- as.data.frame(table(f4_unique$coherent_class), stringsAsFactors = FALSE)
names(class_counts) <- c("class", "n")
p4c <- ggplot(class_counts, aes(x = reorder(class, n), y = n, fill = class)) +
  geom_col(width = 0.62, color = black, linewidth = 0.2) + coord_flip() +
  scale_fill_manual(values = rep(categorical_extended, length.out = nrow(class_counts))) +
  labs(title = "Variant classes", x = NULL, y = "Discordant variants") + compact_theme + theme(legend.position = "none")
f4_direction$direction_label <- ifelse(f4_direction$direction == "EVO2_HIGH_COMPARATOR_LOW",
                                       "Evo 2 high", "Comparator high")
p4d <- ggplot(f4_direction, aes(x = evo2_within_class_percentile, y = comparator_within_class_percentile, color = direction_label)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = grey) +
  geom_point(size = 2.1, alpha = 0.82) +
  scale_color_manual(values = c("Evo 2 high" = categorical[1], "Comparator high" = categorical[4])) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "Outcome-independent rank discordance", x = "Evo 2 within-class percentile", y = "Comparator within-class percentile", color = "Direction") +
  compact_theme + theme(legend.position = "none")
recurrence <- as.data.frame(table(f4_unique$patient_count), stringsAsFactors = FALSE)
names(recurrence) <- c("patient_count", "n")
p4e <- ggplot(recurrence, aes(x = patient_count, y = n, fill = patient_count)) +
  geom_col(width = 0.62, color = black, linewidth = 0.2) +
  scale_fill_manual(values = rep(categorical_extended, length.out = nrow(recurrence))) +
  labs(title = "Recurrence", x = "Patients per variant", y = "Discordant variants") + compact_theme + theme(legend.position = "none")
p4f <- empty_card(
  "Resource boundary",
  sprintf("%d outcome-independent discordant variants\nNo candidate lock\nNo pathogenicity or mechanism claim\nBoth discordance directions retained", nrow(f4_unique)),
  fill = "#F7FBFF", border = categorical[1]
)
figure4 <- (p4a | p4b | p4c) / (p4d | p4e | p4f) +
  plot_layout(heights = c(0.9, 1.1)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial")))
save_cns_figure_quartz(figure4, file.path(figure_root, "figure_4"), height_mm = 130)

# Figure 5: prespecified CP07 incremental-value test
figure5_patient_path <- file.path(source_dir, "figure5_patient_errors.tsv")
if (file.exists(figure5_patient_path)) {
f5_patient <- read_source("figure5_patient_errors.tsv")
f5_boot <- read_source("figure5_bootstrap.tsv")
f5_ord <- read_source("figure5_ordinary_permutation.tsv")
f5_bur <- read_source("figure5_burden_permutation.tsv")
f5_sum <- read_source("figure5_primary_summary.tsv")
paired_long <- rbind(
  data.frame(patient_id = f5_patient$patient_id, model = "Baseline", mae = f5_patient$baseline_mae),
  data.frame(patient_id = f5_patient$patient_id, model = "Extended", mae = f5_patient$extended_mae)
)
p5a <- ggplot(paired_long, aes(x = model, y = mae, group = patient_id)) +
  geom_line(color = grey, alpha = 0.45, linewidth = 0.35) +
  geom_point(aes(color = model), size = 1.3, alpha = 0.75) +
  scale_color_manual(values = c("Baseline" = categorical[1], "Extended" = categorical[4])) +
  labs(title = "Patient-paired error", x = NULL, y = "Within-patient MAE", color = NULL) + compact_theme
p5b <- ggplot(f5_patient, aes(x = delta_mae)) +
  geom_histogram(bins = 18, fill = categorical[1], color = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0, color = black, linetype = 2, linewidth = 0.4) +
  labs(title = "Within-patient change", x = "Baseline − extended MAE", y = "Patients") + compact_theme
p5c <- ggplot(f5_boot, aes(x = delta_mae)) +
  geom_histogram(bins = 30, fill = categorical[3], color = "white", linewidth = 0.15) +
  geom_vline(xintercept = as.numeric(f5_sum$delta_mae), color = accent_red, linewidth = 0.55) +
  geom_vline(xintercept = c(as.numeric(f5_sum$bootstrap_ci_lower), as.numeric(f5_sum$bootstrap_ci_upper)), color = black, linetype = 2, linewidth = 0.4) +
  labs(title = "Frozen patient bootstrap", subtitle = "2,000 replicates; dashed = 95% interval", x = "Delta MAE", y = "Replicates") + compact_theme
perm <- rbind(
  data.frame(mode = "Ordinary (primary)", delta_mae = f5_ord$delta_mae),
  data.frame(mode = "Burden-stratified (sensitivity)", delta_mae = f5_bur$delta_mae)
)
perm$mode <- factor(
  perm$mode,
  levels = c("Ordinary (primary)", "Burden-stratified (sensitivity)")
)
p5d <- ggplot(perm, aes(x = delta_mae, fill = mode)) +
  geom_histogram(bins = 28, alpha = 0.72, position = "identity", color = "white", linewidth = 0.12) +
  geom_vline(xintercept = as.numeric(f5_sum$delta_mae), color = accent_red, linewidth = 0.55) +
  facet_wrap(~mode, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c("Ordinary (primary)" = categorical[1], "Burden-stratified (sensitivity)" = categorical[4])) +
  labs(title = "Frozen patient-label permutations", x = "Null delta MAE", y = "Replicates") + compact_theme + theme(legend.position = "none")
p5e <- empty_card(
  "Gate C decision",
  sprintf("Baseline MAE: %.6f\nExtended MAE: %.6f\nObserved ΔMAE: %.6f\nRelative improvement: %.6f%%\n95%% bootstrap: [%.6f, %.6f]\nOrdinary p = %.6f  → FAIL\nBurden p = %.6f  → sensitivity only\nFINAL: FAIL_GATE_C",
          as.numeric(f5_sum$baseline_mae), as.numeric(f5_sum$extended_mae),
          as.numeric(f5_sum$delta_mae),
          100 * as.numeric(f5_sum$delta_mae) / as.numeric(f5_sum$baseline_mae),
          as.numeric(f5_sum$bootstrap_ci_lower), as.numeric(f5_sum$bootstrap_ci_upper),
          as.numeric(f5_sum$ordinary_permutation_p), as.numeric(f5_sum$burden_stratified_permutation_p)),
  fill = "#FFF5F5", border = accent_red, body_size = 2.15
)
figure5 <- (p5a | p5b | p5c) / (p5d | p5e) +
  plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial")))
save_cns_figure_quartz(figure5, file.path(figure_root, "figure_5"), height_mm = 135)
} else {
  message("Skipping Figure 5: patient-level source rows are intentionally excluded from the public repository; the rendered figure is distributed under figures/main/.")
}

# Figure 6: robustness and applicability boundary
f6_rob <- read_source("figure6_robustness.tsv")
f6_modes <- read_source("figure6_post_gate_modes.tsv")
mandatory <- f6_rob[f6_rob$analysis_family %in% c("primary", "mandatory_sensitivity", "influence") & f6_rob$status == "COMPLETE", ]
mandatory$delta <- as.numeric(mandatory$delta_mae)
mandatory$low <- suppressWarnings(as.numeric(mandatory$bootstrap_ci_lower))
mandatory$high <- suppressWarnings(as.numeric(mandatory$bootstrap_ci_upper))
robustness_labels <- c(
  "primary" = "Primary",
  "remove_multi_sample_patients" = "Remove multi-sample patients",
  "deterministic_index_sample" = "Deterministic index sample",
  "remove_tp53_rb1" = "Remove TP53/RB1",
  "strand_concordant_only" = "Strand-concordant only",
  "forward_only_evo2" = "Forward-only Evo 2",
  "reverse_complement_only_evo2" = "RC-only Evo 2",
  "mean_evo2_percentile" = "Mean Evo 2 percentile",
  "top_two_evo2_percentile_sum_zero_padded" = "Top-two percentile sum",
  "leave_one_patient_out_influence" = "Leave-one-patient-out minimum",
  "leave_one_gene_out_influence" = "Leave-one-gene-out minimum"
)
mandatory$analysis_label <- robustness_labels[mandatory$analysis_id]
p6a <- ggplot(mandatory, aes(
  x = delta,
  y = reorder(analysis_label, delta),
  color = direction_stable,
  shape = direction_stable
)) +
  geom_vline(xintercept = 0, color = black, linetype = 2, linewidth = 0.4) +
  geom_errorbar(aes(xmin = low, xmax = high), orientation = "y",
                width = 0.16, linewidth = 0.4, na.rm = TRUE) +
  geom_point(size = 2.1) +
  scale_color_manual(values = c("true" = categorical[1], "false" = accent_red),
                     breaks = c("true", "false"), labels = c("Yes", "No")) +
  scale_shape_manual(values = c("true" = 16, "false" = 17),
                     breaks = c("true", "false"), labels = c("Yes", "No")) +
  labs(title = "Mandatory robustness", x = "Patient-weighted delta MAE", y = NULL,
       color = "Direction stable", shape = "Direction stable") + compact_theme
strand_modes <- f6_modes[f6_modes$mode %in% c("primary", "strand_concordant_only", "forward_only_evo2", "reverse_complement_only_evo2"), ]
strand_labels <- c(
  "primary" = "Primary", "strand_concordant_only" = "Strand-concordant only",
  "forward_only_evo2" = "Forward-only Evo 2",
  "reverse_complement_only_evo2" = "RC-only Evo 2"
)
strand_modes$mode_label <- strand_labels[strand_modes$mode]
p6b <- ggplot(strand_modes, aes(x = reorder(mode_label, delta_mae), y = delta_mae, fill = delta_mae > 0)) +
  geom_hline(yintercept = 0, color = black, linewidth = 0.4) +
  geom_col(width = 0.62, color = black, linewidth = 0.2) +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = categorical[1], "FALSE" = accent_red)) +
  scale_y_continuous(breaks = c(-0.001, 0, 0.001),
                     labels = scales::label_number(accuracy = 0.001)) +
  labs(title = "Strand implementation", x = NULL, y = "Delta MAE") + compact_theme + theme(legend.position = "none")
class_rows <- f6_rob[f6_rob$analysis_family == "variant_class_direction" & f6_rob$status == "COMPLETE", ]
class_rows$delta <- as.numeric(class_rows$delta_mae)
class_rows$low <- as.numeric(class_rows$bootstrap_ci_lower)
class_rows$high <- as.numeric(class_rows$bootstrap_ci_upper)
class_rows$analysis_label <- gsub("variant class ", "", gsub("_", " ", class_rows$analysis_id))
p6c <- ggplot(class_rows, aes(x = delta, y = reorder(analysis_label, delta))) +
  geom_vline(xintercept = 0, color = black, linetype = 2, linewidth = 0.4) +
  geom_errorbar(aes(xmin = low, xmax = high), orientation = "y",
                width = 0.17, color = grey, linewidth = 0.4) +
  geom_point(size = 2.1, color = categorical[5]) +
  labs(title = "Variant-class directions", subtitle = "Exploratory; no frozen class-specific calibration", x = "Delta MAE", y = NULL) + compact_theme
unavailable <- f6_rob[grepl("UNAVAILABLE", f6_rob$status), ]
p6d <- empty_card(
  "Unavailable prespecified components",
  "Required but unavailable:\n• ultra-large-gene exclusion\n• gene length/opportunity control\n• stable class-specific effect criterion\n\nNot defined after outcome review.",
  fill = "#FFF9EE", border = categorical[4]
)
p6e <- empty_card(
  "TP53/RB1 sensitivity",
  sprintf("Primary ΔMAE: %.6f\nRemove TP53/RB1: %.6f\nSign reversal indicates instability,\nnot a gene-specific mechanism.",
          f6_modes$delta_mae[f6_modes$mode == "primary"],
          f6_modes$delta_mae[f6_modes$mode == "remove_tp53_rb1"]),
  fill = "#FFF5F5", border = accent_red
)
p6f <- empty_card(
  "Applicability boundary",
  "POST_GATE_EXPLORATORY\nDOES_NOT_REOPEN_GATE_C\nNo candidate lock or wet-lab\nescalation. Resource interpretation only.",
  fill = "#F7FBFF", border = categorical[1]
)
p6def <- empty_card(
  "Applicability boundary",
  sprintf("Required unavailable: ultra-large genes;\ngene length/opportunity; stable class criterion.\n\nTP53/RB1 excluded: ΔMAE %.6f\n(sign reversal; instability).\n\nPOST-GATE: GATE C NOT REOPENED\nNo candidate/wet-lab route.",
          f6_modes$delta_mae[f6_modes$mode == "remove_tp53_rb1"]),
  fill = "#F7FBFF", border = categorical[1]
)
figure6_bottom <- (p6c | p6def) + plot_layout(widths = c(1.2, 1))
figure6 <- (p6a | p6b) / figure6_bottom +
  plot_layout(heights = c(1.1, 1.15)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial")))
save_cns_figure_quartz(figure6, file.path(figure_root, "figure_6"), height_mm = 150)

message("Rendered six CP07 resource-pivot figure pairs to: ", figure_root)
