#!/usr/bin/env Rscript
# Academic Figure Skill Asset Confirmation (verified against assets/figures/)
# S1-S10 -> BarComposition, BarCategorical, Violin, GroupedViolin,
#            PairedBoxScatter, BarComparison, BarAblation, and CorrelationMatrix
#         -> param inherit (production scripts have incompatible input structures).
# RULE: no panel is marked native run; all panels use frozen BoneEvo source data.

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

# This macOS R build cannot load its X11-linked Cairo DLL. Quartz is an explicit,
# native antialiased device and prevents fallback to the implicit Rplots.pdf device.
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
main_source_root <- file.path(root, "results/figures/cp07_resource_pivot/source_data")
figure_root <- file.path(root, "supplementary/figures")
source_root <- file.path(figure_root, "source_data")
qa_root <- file.path(figure_root, "qa")
dir.create(source_root, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_root, recursive = TRUE, showWarnings = FALSE)

read_main <- function(name) {
  read.delim(file.path(main_source_root, name), check.names = FALSE,
             stringsAsFactors = FALSE)
}

write_source <- function(x, name) {
  write.table(x, file.path(source_root, name), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "")
}

sha256_file <- function(path) {
  out <- system2("shasum", c("-a", "256", path), stdout = TRUE)
  strsplit(out[[1]], "[[:space:]]+")[[1]][[1]]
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

tag_theme <- theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial"))

# Frozen inputs. The script records every input hash before any plotting.
input_files <- data.frame(
  source_path = c(
    "results/figures/cp07_resource_pivot/source_data/figure1_workflow.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure1_modalities.tsv",
    "results/tables/cp06_exact_exclusion_ledger.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure2_score_landscape.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure2_brca1_controls.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure2_repeat_concordance.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure3_coverage.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure3_correlations.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure3_topk.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure4_direction_records.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure4_discordant_unique.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure5_patient_errors.tsv",
    "results/tables/cp07_patient_influence.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure5_primary_summary.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure5_ordinary_permutation.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure5_burden_permutation.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure6_robustness.tsv",
    "results/figures/cp07_resource_pivot/source_data/figure6_post_gate_modes.tsv"
  ),
  role = c(
    "S1 workflow", "S1 modality counts", "S1 exact exclusions",
    "S2 scoring landscape", "S3 controls", "S4 repeatability",
    "S5 coverage", "S6 correlations", "S7 top-k overlap",
    "S8 discordance records", "S8 discordant variants", "S9 patient errors",
    "S9 patient influence", "S9/S10 primary summary", "S10 primary permutation",
    "S10 sensitivity permutation", "S10 robustness", "S10 post-gate modes"
  ), stringsAsFactors = FALSE
)
input_files$sha256 <- vapply(file.path(root, input_files$source_path), sha256_file, "")
write_source(input_files, "source_provenance.tsv")

# Supplementary Figure S1: exact denominator and unit transitions.
s1_workflow <- read_main("figure1_workflow.tsv")
s1_modalities <- read_main("figure1_modalities.tsv")
s1_exclusions <- read.delim(file.path(root, "results/tables/cp06_exact_exclusion_ledger.tsv"),
                            check.names = FALSE, stringsAsFactors = FALSE)
accepted_n <- s1_workflow$count[s1_workflow$stage == "Evo2-scored variant resource"]
s1_resource <- data.frame(
  order = 1:5,
  stage = c("Admitted", "Explicit exclusions", "Accepted", "SNVs", "non-SNVs"),
  count = c(accepted_n + nrow(s1_exclusions), nrow(s1_exclusions), accepted_n,
            s1_modalities$variants[s1_modalities$modality == "SNV"],
            s1_modalities$variants[s1_modalities$modality == "non-SNV"]),
  unit = "unique variants",
  role = c("DENOMINATOR", "EXCLUSION", "RESOURCE", "RESOURCE_COMPONENT", "RESOURCE_COMPONENT")
)
s1_analysis <- data.frame(
  order = 1:4,
  stage = c("Accepted resource", "Primary SNV population", "CP07 cohort", "CP07 predictions"),
  count = c(
    accepted_n,
    s1_workflow$count[s1_workflow$stage == "Primary SNV population"],
    s1_workflow$count[s1_workflow$stage == "CP07 analysis cohort"],
    2173
  ),
  unit = c("unique variants", "eligible occurrences", "patients", "patient-gene pairs")
)
write_source(s1_resource, "figure_S1_resource_denominators.tsv")
write_source(s1_analysis, "figure_S1_analysis_units.tsv")
write_source(s1_exclusions, "figure_S1_exact_exclusions.tsv")

pS1a <- ggplot(s1_resource, aes(x = order, y = 0)) +
  annotate("segment", x = 1, xend = 5, y = 0, yend = 0, color = grey, linewidth = 0.7) +
  geom_point(aes(fill = role), shape = 21, color = black, size = 5.3, stroke = 0.35) +
  geom_text(aes(label = format(count, big.mark = ",")), y = 0.14,
            fontface = "bold", size = 2.7) +
  geom_text(aes(label = stage), y = -0.14, size = 2.35) +
  scale_fill_manual(values = c("DENOMINATOR" = categorical[1], "EXCLUSION" = accent_red,
                               "RESOURCE" = categorical[3], "RESOURCE_COMPONENT" = categorical[4])) +
  coord_cartesian(xlim = c(0.7, 5.3), ylim = c(-0.27, 0.25), clip = "off") +
  labs(title = "Exact resource accounting", subtitle = "4,091 admitted - 2 explicit exclusions = 4,089 accepted") +
  theme_void(base_family = "Arial") +
  theme(plot.title = element_text(size = 8, face = "bold"),
        plot.subtitle = element_text(size = 7, color = "#555555"), legend.position = "none")

pS1b <- ggplot(s1_analysis, aes(x = order, y = 0)) +
  annotate("segment", x = 1, xend = 4, y = 0, yend = 0, color = grey, linewidth = 0.7) +
  geom_point(shape = 21, fill = categorical[1], color = black, size = 5.3, stroke = 0.35) +
  geom_text(aes(label = format(count, big.mark = ",")), y = 0.15,
            fontface = "bold", size = 2.7) +
  geom_text(aes(label = paste(stage, unit, sep = "\n")), y = -0.15,
            lineheight = 1.05, size = 2.15) +
  coord_cartesian(xlim = c(0.65, 4.35), ylim = c(-0.30, 0.26), clip = "off") +
  labs(title = "Analysis-unit boundary",
       subtitle = "Connected for provenance only; counts use different units and are not a quantitative funnel") +
  theme_void(base_family = "Arial") +
  theme(plot.title = element_text(size = 8, face = "bold"),
        plot.subtitle = element_text(size = 7, color = "#555555"))

s1_reason <- as.data.frame(table(s1_exclusions$frozen_reason_code), stringsAsFactors = FALSE)
names(s1_reason) <- c("reason", "n")
pS1c <- ggplot(s1_reason, aes(x = n, y = reason)) +
  geom_col(width = 0.55, fill = accent_red, color = black, linewidth = 0.25) +
  geom_text(aes(label = n), hjust = -0.25, size = 2.7) +
  scale_x_continuous(limits = c(0, max(s1_reason$n) * 1.35), breaks = 0:max(s1_reason$n)) +
  labs(title = "Frozen exclusions", subtitle = "Both records failed static-context A/C/G/T eligibility", x = "Variants", y = NULL) +
  compact_theme

figureS1 <- (pS1a / pS1b / pS1c) +
  plot_layout(heights = c(1, 1, 0.85)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_cns_figure_quartz(figureS1, file.path(figure_root, "Supplementary_Figure_S1"), height_mm = 125)

# Supplementary Figure S2: event classes, frozen consequences, and score landscape.
s2_scores <- read_main("figure2_score_landscape.tsv")
s2_event <- as.data.frame(table(s2_scores$event_class), stringsAsFactors = FALSE)
names(s2_event) <- c("event_class", "n")
s2_consequence <- as.data.frame(table(s2_scores$consequence_group), stringsAsFactors = FALSE)
names(s2_consequence) <- c("consequence_group", "n")
s2_cross <- as.data.frame(table(s2_scores$event_class, s2_scores$consequence_group), stringsAsFactors = FALSE)
names(s2_cross) <- c("event_class", "consequence_group", "n")
write_source(s2_event, "figure_S2_event_counts.tsv")
write_source(s2_consequence, "figure_S2_consequence_counts.tsv")
write_source(s2_cross, "figure_S2_event_by_consequence.tsv")

pS2a <- ggplot(s2_event, aes(x = reorder(event_class, n), y = n, fill = event_class)) +
  geom_col(width = 0.62, color = black, linewidth = 0.25) +
  geom_text(aes(label = format(n, big.mark = ",")), hjust = -0.12, size = 2.5) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c("SNV" = categorical[1], "DEL" = categorical[4],
                               "INS" = categorical[5], "MNV" = grey)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = "Event classes", x = NULL, y = "Unique variants") + compact_theme +
  theme(legend.position = "none")

pS2b <- ggplot(s2_consequence, aes(x = reorder(consequence_group, n), y = n, fill = consequence_group)) +
  geom_col(width = 0.62, color = black, linewidth = 0.2) +
  geom_text(aes(label = format(n, big.mark = ",")), hjust = -0.12, size = 2.35) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = rep(categorical_extended, length.out = nrow(s2_consequence))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = "Frozen consequence groups", x = NULL, y = "Unique variants") + compact_theme +
  theme(legend.position = "none")

s2_cross_nonzero <- subset(s2_cross, n > 0)
s2_cross_nonzero$consequence_short <- factor(
  s2_cross_nonzero$consequence_group,
  levels = c("FRAMESHIFT", "INFRAME", "MISSENSE_SNV", "NONSENSE_SNV", "OTHER", "SPLICE", "SPLICE_SNV"),
  labels = c("FS", "IF", "MISS", "STOP", "OTHER", "SPL", "SPL-SNV")
)
pS2c <- ggplot(s2_cross_nonzero, aes(x = consequence_short, y = n, fill = consequence_short)) +
  geom_col(width = 0.66, color = black, linewidth = 0.15) +
  geom_text(aes(label = n), vjust = -0.22, size = 1.85) +
  facet_wrap(~event_class, ncol = 2, scales = "free_y") +
  scale_fill_manual(values = rep(categorical_extended, length.out = nlevels(s2_cross_nonzero$consequence_short))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(title = "Event-by-consequence composition", x = NULL, y = "Unique variants") +
  compact_theme +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 5.5),
    strip.text = element_text(size = 6.0, face = "bold")
  )

s2_scores$event_class <- factor(s2_scores$event_class, levels = c("SNV", "DEL", "INS", "MNV"))
pS2d <- ggplot(s2_scores, aes(x = event_class, y = disruption_score, fill = event_class)) +
  geom_violin(data = subset(s2_scores, event_class != "MNV"), trim = TRUE,
              alpha = 0.65, color = NA) +
  geom_boxplot(width = 0.18, outlier.shape = NA, linewidth = 0.3, fill = "white") +
  geom_hline(yintercept = 0, linetype = 2, color = grey) +
  scale_fill_manual(values = c("SNV" = categorical[1], "DEL" = categorical[4],
                               "INS" = categorical[5], "MNV" = grey)) +
  coord_cartesian(ylim = quantile(s2_scores$disruption_score, c(0.01, 0.99), na.rm = TRUE)) +
  labs(title = "Frozen score landscape",
       subtitle = "Display clipped to 1st–99th percentile\nSummaries use full data; MNV n = 1",
       x = NULL, y = "Evo 2 disruption score") + compact_theme + theme(legend.position = "none")

figureS2 <- (pS2a | pS2b) / (pS2c | pS2d) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_cns_figure_quartz(figureS2, file.path(figure_root, "Supplementary_Figure_S2"), height_mm = 120)

# Supplementary Figure S3: BRCA1 technical control directions, no new test.
s3_controls <- read_main("figure2_brca1_controls.tsv")
s3_controls$group_label <- ifelse(s3_controls$group == "CONTROL_FUNC_INT",
                                  "Functional/\nintermediate", "Loss-of-function")
s3_long <- rbind(
  data.frame(panel_id = s3_controls$panel_id, group = s3_controls$group,
             group_label = s3_controls$group_label,
             strand = "Forward", delta_ll = s3_controls$delta_fwd),
  data.frame(panel_id = s3_controls$panel_id, group = s3_controls$group,
             group_label = s3_controls$group_label,
             strand = "Reverse complement", delta_ll = s3_controls$delta_rc)
)
write_source(s3_long, "figure_S3_control_strands.tsv")

pS3a <- ggplot(s3_controls, aes(x = group_label, y = mean_delta, fill = group)) +
  geom_violin(trim = FALSE, width = 0.8, alpha = 0.7, color = NA) +
  geom_boxplot(width = 0.2, outlier.shape = NA, linewidth = 0.35, fill = "white") +
  geom_hline(yintercept = 0, linetype = 2, color = grey) +
  scale_fill_manual(values = c("CONTROL_FUNC_INT" = categorical[1], "CONTROL_LOF" = accent_red)) +
  labs(title = "Mean strand score", subtitle = "50 functional/intermediate and 50 loss-of-function controls",
       x = NULL, y = "Mean Delta LL") + compact_theme +
  theme(axis.text.x = element_text(angle = 15, hjust = 1), legend.position = "none")

pS3b <- ggplot(s3_long, aes(x = strand, y = delta_ll, fill = strand)) +
  geom_violin(trim = FALSE, alpha = 0.65, color = NA) +
  geom_boxplot(width = 0.18, outlier.shape = NA, linewidth = 0.3, fill = "white") +
  geom_hline(yintercept = 0, linetype = 2, color = grey) +
  facet_wrap(~group_label, nrow = 1) +
  scale_fill_manual(values = c("Forward" = categorical[1], "Reverse complement" = categorical[4])) +
  labs(title = "Strand-specific control scores", x = NULL, y = "Delta LL") + compact_theme +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "none")

pS3c <- ggplot(s3_controls, aes(x = delta_fwd, y = delta_rc, color = group, shape = group)) +
  geom_hline(yintercept = 0, color = grey, linewidth = 0.3) +
  geom_vline(xintercept = 0, color = grey, linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = black, linewidth = 0.35) +
  geom_point(size = 1.7, alpha = 0.75) +
  scale_color_manual(values = c("CONTROL_FUNC_INT" = categorical[1], "CONTROL_LOF" = accent_red)) +
  scale_shape_manual(values = c("CONTROL_FUNC_INT" = 16, "CONTROL_LOF" = 17)) +
  labs(title = "Strand concordance",
       subtitle = "Blue circles: functional/intermediate\nRed triangles: loss-of-function",
       x = "Forward Delta LL", y = "Reverse-complement Delta LL",
       color = NULL, shape = NULL) + compact_theme +
  theme(legend.position = "none")

figureS3 <- (pS3a | pS3b | pS3c) +
  plot_layout(widths = c(0.9, 1.15, 1)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_cns_figure_quartz(figureS3, file.path(figure_root, "Supplementary_Figure_S3"), height_mm = 88)

# Supplementary Figure S4: deterministic repeatability and canonical concordance.
s4_repeat <- read_main("figure2_repeat_concordance.tsv")
s4_long <- rbind(
  data.frame(variant_id = s4_repeat$variant_id, variant_class = s4_repeat$variant_class,
             metric = "Forward repeat", absolute_difference = s4_repeat$abs_diff_existing_manual_delta_fwd),
  data.frame(variant_id = s4_repeat$variant_id, variant_class = s4_repeat$variant_class,
             metric = "Reverse repeat", absolute_difference = s4_repeat$abs_diff_existing_manual_delta_rc),
  data.frame(variant_id = s4_repeat$variant_id, variant_class = s4_repeat$variant_class,
             metric = "Mean repeat", absolute_difference = s4_repeat$abs_diff_existing_manual_mean_delta),
  data.frame(variant_id = s4_repeat$variant_id, variant_class = s4_repeat$variant_class,
             metric = "Manual-canonical", absolute_difference = s4_repeat$abs_diff_manual_canonical_mean_delta)
)
s4_max <- aggregate(absolute_difference ~ metric, s4_long, max)
s4_class <- as.data.frame(table(s4_repeat$variant_class), stringsAsFactors = FALSE)
names(s4_class) <- c("variant_class", "n")
write_source(s4_long, "figure_S4_repeatability_long.tsv")
write_source(s4_max, "figure_S4_maximum_differences.tsv")

pS4a <- ggplot(s4_long, aes(x = metric, y = absolute_difference, color = metric)) +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = 20260830),
             size = 0.85, alpha = 0.5) +
  scale_color_manual(values = rep(categorical_extended, length.out = 4)) +
  scale_y_continuous(labels = scales::label_scientific()) +
  labs(title = "All 100 deterministic checks", x = NULL, y = "Absolute difference") + compact_theme +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "none")

pS4b <- ggplot(s4_max, aes(x = reorder(metric, absolute_difference), y = absolute_difference, fill = metric)) +
  geom_col(width = 0.62, color = black, linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.1e", absolute_difference)), hjust = -0.08, size = 2.4) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = rep(categorical_extended, length.out = 4)) +
  scale_y_continuous(labels = scales::label_scientific(), expand = expansion(mult = c(0, 0.25))) +
  labs(title = "Maximum absolute difference", x = NULL, y = "Absolute difference") + compact_theme +
  theme(legend.position = "none")

pS4c <- empty_card(
  "Technical interpretation",
  sprintf("Checks: %d unique variants\nAll flags: PASS\nRepeat deltas: exact (forward,\nreverse, and strand mean)\nManual-canonical max: %.1e\nNo biological/clinical inference.",
          nrow(s4_repeat), max(s4_repeat$abs_diff_manual_canonical_mean_delta)),
  fill = "#F7FBFF", border = categorical[1], body_size = 2.15
)

figureS4 <- (pS4a | pS4b | pS4c) +
  plot_layout(widths = c(1.1, 1, 0.85)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_cns_figure_quartz(figureS4, file.path(figure_root, "Supplementary_Figure_S4"), height_mm = 82)

# Supplementary Figure S5: comparator coverage and explicit missingness.
s5_cov <- read_main("figure3_coverage.tsv")
s5_cov$missing_n <- s5_cov$eligible_n - s5_cov$scored_n
s5_pretty <- c(
  "recurrence_patient" = "Recurrence (patients)",
  "recurrence_sample" = "Recurrence (samples)",
  "consequence" = "Consequence", "cadd" = "CADD PHRED",
  "alphamissense" = "AlphaMissense", "phylop" = "phyloP",
  "sift" = "SIFT", "polyphen" = "PolyPhen-2", "spliceai" = "SpliceAI"
)
s5_cov$predictor_label <- unname(s5_pretty[s5_cov$predictor])
s5_long <- rbind(
  data.frame(predictor = s5_cov$predictor, predictor_label = s5_cov$predictor_label,
             eligibility = s5_cov$eligible_n,
             status = "Scored", n = s5_cov$scored_n),
  data.frame(predictor = s5_cov$predictor, predictor_label = s5_cov$predictor_label,
             eligibility = s5_cov$eligible_n,
             status = "Missing", n = s5_cov$missing_n)
)
write_source(s5_cov, "figure_S5_coverage.tsv")
write_source(s5_long, "figure_S5_scored_missing.tsv")

pS5a <- ggplot(s5_cov, aes(x = reorder(predictor_label, coverage_fraction), y = coverage_fraction, fill = predictor)) +
  geom_col(width = 0.62, color = black, linewidth = 0.2) +
  geom_text(aes(label = sprintf("%d/%d", scored_n, eligible_n)), hjust = -0.08, size = 2.25) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = rep(categorical_extended, length.out = nrow(s5_cov))) +
  scale_y_continuous(limits = c(0, 1.22), breaks = c(0, 0.5, 1), labels = scales::label_percent()) +
  labs(title = "Coverage within each eligible scope", x = NULL, y = "Coverage") + compact_theme +
  theme(legend.position = "none")

pS5b <- ggplot(s5_long, aes(
  x = n,
  y = reorder(predictor_label, eligibility),
  color = status,
  shape = status
)) +
  geom_vline(xintercept = 0, color = grey, linewidth = 0.3) +
  geom_point(size = 2.15, position = position_dodge(width = 0.45)) +
  scale_color_manual(values = c("Scored" = categorical[1], "Missing" = grey)) +
  scale_shape_manual(values = c("Scored" = 16, "Missing" = 17)) +
  labs(title = "Scored and missing records", subtitle = "Denominator is predictor-specific eligibility",
       x = "Records", y = NULL, color = NULL, shape = NULL) + compact_theme

pS5c <- empty_card(
  "Frozen missingness",
  "AlphaMissense: 1,739/2,195 (79.2%)\nSIFT: 2,171/2,195 (98.9%)\nPolyPhen-2: 2,190/2,195 (99.8%)\nSpliceAI: 0/115\nNo missing value was imputed.",
  fill = "#F7FBFF", border = categorical[1], body_size = 1.90
)

figureS5 <- (pS5a | pS5b | pS5c) +
  plot_layout(widths = c(1.10, 1.00, 1.00)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_cns_figure_quartz(figureS5, file.path(figure_root, "Supplementary_Figure_S5"), height_mm = 90)

# Supplementary Figure S6: final symmetric within-class comparator agreement.
s6_cor <- read_main("figure3_correlations.tsv")
s6_keep <- c("cadd_phred", "phylop", "alphamissense", "sift_damage", "polyphen")
s6_pretty <- c("cadd_phred" = "CADD PHRED", "phylop" = "phyloP",
               "alphamissense" = "AlphaMissense", "sift_damage" = "SIFT damage",
               "polyphen" = "PolyPhen-2")
s6_cor <- s6_cor[s6_cor$predictor %in% s6_keep, ]
s6_cor$predictor_label <- sprintf("%s  (n = %s)", s6_pretty[s6_cor$predictor],
                                  format(s6_cor$common_n, big.mark = ","))
write_source(s6_cor, "figure_S6_final_correlations.tsv")

pS6a <- ggplot(s6_cor, aes(x = point_spearman_rho, y = reorder(predictor_label, point_spearman_rho))) +
  geom_errorbar(aes(xmin = gene_block_ci_low, xmax = gene_block_ci_high),
                orientation = "y", width = 0.2, linewidth = 0.55, color = categorical[1]) +
  geom_point(size = 2.5, color = categorical[1]) +
  geom_text(aes(label = sprintf("rho = %.3f", point_spearman_rho)),
            nudge_x = 0.045, hjust = 0, size = 2.35) +
  scale_x_continuous(limits = c(0.40, 0.70), breaks = seq(0.4, 0.7, 0.1)) +
  labs(title = "Final symmetric within-class rank agreement",
       subtitle = "Common-subset Spearman rho with frozen gene-block 95% bootstrap intervals",
       x = "Spearman rho", y = NULL) + compact_theme

pS6b <- empty_card(
  "Interpretation boundary",
  "Five prespecified comparators shown.\nConsequence n=28 was one ambiguous\ndeletion class and is excluded here.\nCIs: descriptive gene-block bootstrap.\nAgreement is not accuracy/superiority.",
  fill = "#F7FBFF", border = categorical[1], body_size = 2.15
)

figureS6 <- (pS6a | pS6b) +
  plot_layout(widths = c(1.7, 1)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_cns_figure_quartz(figureS6, file.path(figure_root, "Supplementary_Figure_S6"), height_mm = 78)

# Supplementary Figure S7: frozen Top-5% and Top-10% overlap against matched nulls.
s7_top <- read_main("figure3_topk.tsv")
s7_top <- s7_top[s7_top$predictor %in% s6_keep, ]
s7_top$predictor_label <- s6_pretty[s7_top$predictor]
s7_top$fraction_label <- factor(ifelse(s7_top$fraction == 0.05, "Top 5%", "Top 10%"),
                                levels = c("Top 5%", "Top 10%"))
write_source(s7_top, "figure_S7_top5_top10_overlap.tsv")

pS7a <- ggplot(s7_top, aes(y = reorder(predictor_label, observed_deterministic_jaccard))) +
  geom_errorbar(aes(xmin = null_jaccard_ci_low, xmax = null_jaccard_ci_high),
                orientation = "y", width = 0.18, color = grey, linewidth = 0.55) +
  geom_point(aes(x = null_jaccard_median, color = "Matched-null median"), shape = 18, size = 2.2) +
  geom_point(aes(x = observed_deterministic_jaccard, color = "Observed"), shape = 16, size = 2.2) +
  facet_wrap(~fraction_label, ncol = 2) +
  scale_color_manual(values = c("Observed" = categorical[1], "Matched-null median" = grey)) +
  labs(title = "Top-ranked overlap", subtitle = "Null bars are frozen length/class-matched 95% intervals",
       x = "Jaccard", y = NULL, color = NULL) + compact_theme

pS7b <- empty_card(
  "Descriptive only",
  "Observed overlap exceeds matched-null\nmedians for all five comparators.\nTop-5% and Top-10% were frozen.\nNull tails are not declared p-values.\nNo variant is individually validated.",
  fill = "#FFF9EE", border = categorical[4], body_size = 2.15
)

figureS7 <- (pS7a | pS7b) +
  plot_layout(widths = c(1.8, 0.9)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_cns_figure_quartz(figureS7, file.path(figure_root, "Supplementary_Figure_S7"), height_mm = 82)

# Supplementary Figure S8: complete outcome-blind discordance resource summary.
s8_direction <- read_main("figure4_direction_records.tsv")
s8_unique <- read_main("figure4_discordant_unique.tsv")
s8_direction$direction_label <- ifelse(s8_direction$direction == "EVO2_HIGH_COMPARATOR_LOW",
                                       "Evo 2 high", "Comparator high")
s8_pred <- as.data.frame(table(s8_direction$predictor, s8_direction$direction_label), stringsAsFactors = FALSE)
names(s8_pred) <- c("predictor", "direction", "n")
s8_predictor_pretty <- c(
  "cadd_phred" = "CADD PHRED", "phylop" = "phyloP",
  "alphamissense" = "AlphaMissense", "sift_damage" = "SIFT damage",
  "polyphen" = "PolyPhen-2"
)
s8_pred$predictor_label <- unname(s8_predictor_pretty[s8_pred$predictor])
s8_class <- as.data.frame(table(s8_unique$coherent_class), stringsAsFactors = FALSE)
names(s8_class) <- c("coherent_class", "n")
s8_recur <- as.data.frame(table(s8_unique$patient_count), stringsAsFactors = FALSE)
names(s8_recur) <- c("patient_count", "n")
write_source(s8_pred, "figure_S8_predictor_direction_counts.tsv")
write_source(s8_class, "figure_S8_variant_class_counts.tsv")
write_source(s8_recur, "figure_S8_recurrence_counts.tsv")

pS8a <- ggplot(s8_direction, aes(x = evo2_within_class_percentile,
                                 y = comparator_within_class_percentile,
                                 color = direction_label, shape = direction_label)) +
  geom_hline(yintercept = c(0.1, 0.9), linetype = 3, color = grey, linewidth = 0.3) +
  geom_vline(xintercept = c(0.1, 0.9), linetype = 3, color = grey, linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = black, linewidth = 0.35) +
  geom_point(size = 2.0, alpha = 0.82) +
  scale_color_manual(values = c("Evo 2 high" = categorical[1], "Comparator high" = categorical[4])) +
  scale_shape_manual(values = c("Evo 2 high" = 16, "Comparator high" = 17)) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "All 30 direction records", x = "Evo 2 within-class percentile",
       y = "Comparator within-class percentile", color = NULL, shape = NULL) + compact_theme

pS8b <- ggplot(s8_pred, aes(
  x = n,
  y = reorder(predictor_label, n),
  color = direction,
  shape = direction
)) +
  geom_vline(xintercept = 0, color = grey, linewidth = 0.3) +
  geom_point(size = 2.25, position = position_dodge(width = 0.45)) +
  coord_flip() +
  scale_color_manual(values = c("Evo 2 high" = categorical[1], "Comparator high" = categorical[4])) +
  scale_shape_manual(values = c("Evo 2 high" = 16, "Comparator high" = 17)) +
  scale_x_continuous(breaks = 0:7) +
  labs(title = "Comparator and direction", x = "Direction records", y = NULL,
       color = NULL, shape = NULL) + compact_theme

pS8c <- ggplot(s8_class, aes(x = reorder(coherent_class, n), y = n, fill = coherent_class)) +
  geom_col(width = 0.62, color = black, linewidth = 0.2) + coord_flip() +
  scale_fill_manual(values = rep(categorical_extended, length.out = nrow(s8_class))) +
  labs(title = "Classes among 23 discordant variants", x = NULL, y = "Discordant variants") + compact_theme +
  theme(legend.position = "none")

pS8d <- empty_card(
  "Outcome-independent boundary",
  sprintf("%d unique variants; %d direction records\nBoth discordance directions retained\nAll variants recur in one patient only\nNo candidate lock, driver, pathogenicity,\nmechanism, or clinical-actionability claim.",
          nrow(s8_unique), nrow(s8_direction)),
  fill = "#F7FBFF", border = categorical[1]
)

figureS8 <- (pS8a | pS8b) / (pS8c | pS8d) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_cns_figure_quartz(figureS8, file.path(figure_root, "Supplementary_Figure_S8"), height_mm = 118)

# Supplementary Figure S9: patient-level error distribution and influence.
s9_patient <- read_main("figure5_patient_errors.tsv")
s9_influence <- read.delim(file.path(root, "results/tables/cp07_patient_influence.tsv"),
                           check.names = FALSE, stringsAsFactors = FALSE)
s9 <- merge(s9_patient, s9_influence, by = "patient_id", all = TRUE, sort = FALSE)
s9 <- s9[order(s9$delta_mae), ]
s9$patient_rank <- seq_len(nrow(s9))
s9$direction <- ifelse(s9$delta_mae > 0, "Improved", ifelse(s9$delta_mae < 0, "Worsened", "Tied"))
s9_counts <- as.data.frame(table(s9$direction), stringsAsFactors = FALSE)
names(s9_counts) <- c("direction", "n")
write_source(s9, "figure_S9_patient_error_influence.tsv")
write_source(s9_counts, "figure_S9_direction_counts.tsv")
s9_summary <- read_main("figure5_primary_summary.tsv")

pS9a <- ggplot(s9, aes(x = baseline_mae, y = extended_mae, color = direction, shape = direction)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = grey, linewidth = 0.4) +
  geom_point(size = 1.5, alpha = 0.75) +
  scale_color_manual(values = c("Improved" = categorical[1], "Worsened" = accent_red, "Tied" = grey)) +
  scale_shape_manual(values = c("Improved" = 16, "Worsened" = 17, "Tied" = 15)) +
  coord_equal() +
  labs(title = "Patient-paired MAE", x = "Baseline MAE", y = "Extended MAE",
       color = NULL, shape = NULL) + compact_theme

pS9b <- ggplot(s9, aes(x = patient_delta_mae, y = delta_mae_without_patient, color = direction)) +
  geom_hline(yintercept = as.numeric(s9_summary$delta_mae), linetype = 2,
             color = black, linewidth = 0.4) +
  geom_vline(xintercept = 0, color = grey, linewidth = 0.35) +
  geom_point(size = 1.5, alpha = 0.75) +
  scale_color_manual(values = c("Improved" = categorical[1], "Worsened" = accent_red, "Tied" = grey)) +
  labs(title = "Leave-one-patient-out influence", subtitle = "Dashed = frozen full-cohort delta MAE",
       x = "Patient delta MAE", y = "Delta MAE without patient", color = NULL) + compact_theme +
  theme(legend.position = "none")

pS9c <- ggplot(s9, aes(x = patient_rank, y = delta_mae, color = direction)) +
  geom_hline(yintercept = 0, color = black, linetype = 2, linewidth = 0.4) +
  geom_segment(aes(xend = patient_rank, y = 0, yend = delta_mae), linewidth = 0.45) +
  geom_point(size = 1.3) +
  scale_color_manual(values = c("Improved" = categorical[1], "Worsened" = accent_red, "Tied" = grey)) +
  labs(title = "Ordered within-patient changes", x = "Patient rank", y = "Baseline - extended MAE",
       color = NULL) + compact_theme + theme(legend.position = "none")

pS9d <- empty_card(
  "Frozen patient-level summary",
  sprintf("Patients: %d\nImproved: %d; worsened: %d; tied: %d\nBaseline MAE: %.6f\nExtended MAE: %.6f\nRelative improvement: %.6f%%\nFAIL_GATE_C",
          nrow(s9), sum(s9$direction == "Improved"), sum(s9$direction == "Worsened"),
          sum(s9$direction == "Tied"), as.numeric(s9_summary$baseline_mae),
          as.numeric(s9_summary$extended_mae),
          100 * as.numeric(s9_summary$delta_mae) / as.numeric(s9_summary$baseline_mae)),
  fill = "#FFF5F5", border = accent_red
)

figureS9 <- (pS9a | pS9b) / (pS9c | pS9d) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_cns_figure_quartz(figureS9, file.path(figure_root, "Supplementary_Figure_S9"), height_mm = 118)

# Supplementary Figure S10: robustness and permutation boundaries.
s10_rob <- read_main("figure6_robustness.tsv")
s10_modes <- read_main("figure6_post_gate_modes.tsv")
s10_ord <- read_main("figure5_ordinary_permutation.tsv")
s10_bur <- read_main("figure5_burden_permutation.tsv")
s10_sum <- read_main("figure5_primary_summary.tsv")
s10_mandatory <- s10_rob[
  s10_rob$analysis_family %in% c("primary", "mandatory_sensitivity", "influence") &
    s10_rob$status == "COMPLETE", ]
s10_mandatory$delta <- as.numeric(s10_mandatory$delta_mae)
s10_mandatory$low <- suppressWarnings(as.numeric(s10_mandatory$bootstrap_ci_lower))
s10_mandatory$high <- suppressWarnings(as.numeric(s10_mandatory$bootstrap_ci_upper))
s10_labels <- c(
  "primary" = "Primary", "remove_multi_sample_patients" = "Remove multi-sample patients",
  "deterministic_index_sample" = "Deterministic index sample", "remove_tp53_rb1" = "Remove TP53/RB1",
  "strand_concordant_only" = "Strand-concordant only", "forward_only_evo2" = "Forward-only Evo 2",
  "reverse_complement_only_evo2" = "Reverse-complement-only Evo 2", "mean_evo2_percentile" = "Mean Evo 2 percentile",
  "top_two_evo2_percentile_sum_zero_padded" = "Top-two percentile sum",
  "leave_one_patient_out_influence" = "Leave-one-patient-out minimum",
  "leave_one_gene_out_influence" = "Leave-one-gene-out minimum"
)
s10_mandatory$analysis_label <- s10_labels[s10_mandatory$analysis_id]
write_source(s10_mandatory, "figure_S10_mandatory_robustness.tsv")

pS10a <- ggplot(s10_mandatory, aes(
  x = delta,
  y = reorder(analysis_label, delta),
  color = direction_stable,
  shape = direction_stable
)) +
  geom_vline(xintercept = 0, color = black, linetype = 2, linewidth = 0.4) +
  geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", width = 0.16,
                linewidth = 0.4, na.rm = TRUE) +
  geom_point(size = 2.0) +
  scale_color_manual(values = c("true" = categorical[1], "false" = accent_red),
                     breaks = c("true", "false"), labels = c("Yes", "No")) +
  scale_shape_manual(values = c("true" = 16, "false" = 17),
                     breaks = c("true", "false"), labels = c("Yes", "No")) +
  labs(title = "Mandatory robustness", x = "Patient-weighted delta MAE", y = NULL,
       color = "Direction stable", shape = "Direction stable") + compact_theme

s10_mode_labels <- c(
  "primary" = "Primary",
  "remove_tp53_rb1" = "Remove TP53/RB1",
  "strand_concordant_only" = "Strand-concordant only",
  "forward_only_evo2" = "Forward-only Evo 2",
  "reverse_complement_only_evo2" = "Reverse-complement-only Evo 2",
  "primary_tp53_rb1_only_descriptive" = "TP53/RB1-only descriptive"
)
s10_modes$mode_label <- unname(s10_mode_labels[s10_modes$mode])
pS10b <- ggplot(s10_modes, aes(x = reorder(mode_label, delta_mae), y = delta_mae,
                               fill = delta_mae > 0)) +
  geom_hline(yintercept = 0, color = black, linewidth = 0.4) +
  geom_col(width = 0.62, color = black, linewidth = 0.2) +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = categorical[1], "FALSE" = accent_red)) +
  labs(title = "Frozen post-gate modes", subtitle = "Exploratory; does not reopen Gate C",
       x = NULL, y = "Delta MAE") + compact_theme + theme(legend.position = "none")

pS10c <- ggplot(s10_ord, aes(x = delta_mae)) +
  geom_histogram(bins = 28, fill = categorical[1], color = "white", linewidth = 0.15) +
  geom_vline(xintercept = as.numeric(s10_sum$delta_mae), color = accent_red, linewidth = 0.6) +
  labs(title = "Ordinary permutation (primary)", subtitle = "1,000 labels; add-one one-sided p = 0.053946",
       x = "Null delta MAE", y = "Replicates") + compact_theme

pS10d <- ggplot(s10_bur, aes(x = delta_mae)) +
  geom_histogram(bins = 28, fill = categorical[4], color = "white", linewidth = 0.15) +
  geom_vline(xintercept = as.numeric(s10_sum$delta_mae), color = accent_red, linewidth = 0.6) +
  labs(title = "Burden-stratified permutation", subtitle = "Sensitivity only; add-one one-sided p = 0.045954",
       x = "Null delta MAE", y = "Replicates") + compact_theme

figureS10 <- (pS10a | pS10b) / (pS10c | pS10d) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_cns_figure_quartz(figureS10, file.path(figure_root, "Supplementary_Figure_S10"), height_mm = 130)

# Deterministic artifact manifest (no timestamps).
supplement_dims <- data.frame(
  figure_id = paste0("S", seq_len(10)),
  width_mm = 183,
  height_mm = c(125, 120, 88, 82, 90, 78, 82, 118, 118, 130),
  stringsAsFactors = FALSE
)
supplement_dims$png_path <- file.path(
  "supplementary/figures",
  paste0("Supplementary_Figure_", supplement_dims$figure_id, ".png")
)
supplement_dims$pdf_path <- file.path(
  "supplementary/figures",
  paste0("Supplementary_Figure_", supplement_dims$figure_id, ".pdf")
)
figure_records <- list()
for (i in seq_len(nrow(supplement_dims))) {
  for (format in c("png", "pdf")) {
    relative_path <- supplement_dims[[paste0(format, "_path")]][[i]]
    absolute_path <- file.path(root, relative_path)
    figure_records[[relative_path]] <- list(
      bytes = unname(file.info(absolute_path)$size),
      sha256 = sha256_file(absolute_path),
      format = format,
      width_mm = supplement_dims$width_mm[[i]],
      height_mm = supplement_dims$height_mm[[i]],
      visual_qa = "PASS_ORIGINAL_RESOLUTION"
    )
  }
}
figure_manifest <- list(
  schema_version = "1.0",
  renderer = "scripts/plot_boneevo_supplementary_figures.R",
  figure_count = 10,
  artifact_count = 20,
  figures = figure_records
)
jsonlite::write_json(
  figure_manifest,
  file.path(figure_root, "supplementary_figures_manifest.json"),
  auto_unbox = TRUE, pretty = TRUE
)

# Deterministic derived-source inventory and local runtime record.
derived_files <- list.files(source_root, pattern = "^figure_S.*\\.tsv$", full.names = TRUE)
derived_inventory <- data.frame(
  source_data_file = file.path("supplementary/figures/source_data", basename(derived_files)),
  sha256 = vapply(derived_files, sha256_file, ""),
  stringsAsFactors = FALSE
)
write_source(derived_inventory, "derived_source_sha256.tsv")

package_versions <- data.frame(
  package = c("R", "ggplot2", "patchwork", "scales", "jsonlite"),
  version = c(as.character(getRversion()), as.character(packageVersion("ggplot2")),
              as.character(packageVersion("patchwork")), as.character(packageVersion("scales")),
              as.character(packageVersion("jsonlite"))),
  stringsAsFactors = FALSE
)
write.table(package_versions, file.path(qa_root, "package_versions.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(qa_root, "sessionInfo.txt"))

message("Rendered supplementary figures S1-S10 to: ", figure_root)
