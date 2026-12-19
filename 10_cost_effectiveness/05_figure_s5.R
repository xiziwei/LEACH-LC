#!/usr/bin/env Rscript
# Single-panel cost-effectiveness frontier with incremental NMB annotations.
# Structural adaptation of the established R frontier workflow.
# Claim: the 0.40% candidate has the highest mean NMB at two-times 2025 GDP.
# All 135 supplied strategies remain at their original QALY coordinates.
options(stringsAsFactors = FALSE, width = 160)
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))
args <- commandArgs(FALSE)
script_path <- normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE)), winslash = "/")
audit_dir <- dirname(script_path)
output_dir <- dirname(audit_dir)
revaluation_dir <- dirname(dirname(output_dir))
cost_root <- dirname(revaluation_dir)
input_dir <- file.path(cost_root, "LEACH_manuscript_economics_20261105", "data")
source_file <- file.path(input_dir, "TableS12_all135_strategies.csv")
frontier_file <- file.path(input_dir, "TableS12_efficiency_frontier.csv")
lib_candidates <- c("C:/Users/USER/.codex/.r-medical-graphics-library",
                    file.path(Sys.getenv("LOCALAPPDATA"), "R", "r-medical-graphics-library"))
.libPaths(unique(c(lib_candidates[dir.exists(lib_candidates)], .libPaths())))
pkgs <- c("ggplot2", "ragg", "svglite", "jsonlite", "digest", "magick")
stopifnot(all(vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)))
suppressPackageStartupMessages(library(ggplot2))
if (requireNamespace("showtext", quietly = TRUE)) showtext::showtext_auto(FALSE)

cost_factor <- 0.9885051449691302
wtp <- 27906.032563804616
width_mm <- 185
height_mm <- 140
dpi <- 700
font_family <- "Arial"
sha <- function(p) {
  con <- file(p, open = "rb")
  on.exit(close(con))
  digest::digest(readBin(con, what = "raw", n = file.info(p)$size), algo = "sha256", serialize = FALSE)
}
d <- read.csv(source_file, check.names = FALSE)
frontier <- read.csv(frontier_file, check.names = FALSE)
stopifnot(nrow(d) == 135L, !anyDuplicated(d$strategy_id), all(is.finite(d$cost_discounted)),
          all(is.finite(d$qalys_discounted)), all(d$individual_trials == 10000L),
          nrow(frontier) == 8L, all(frontier$strategy_id %in% d$strategy_id))
ref <- d[d$strategy_id == "NoScreen", ]
stopifnot(nrow(ref) == 1L,
          max(abs(d$delta_cost - (d$cost_discounted - ref$cost_discounted))) < 1e-8,
          max(abs(d$delta_qaly - (d$qalys_discounted - ref$qalys_discounted))) < 1e-10)
d$cost_2025 <- d$cost_discounted * cost_factor
d$delta_cost_2025 <- d$delta_cost * cost_factor
d$mean_nmb_2025 <- wtp * d$qalys_discounted - d$cost_2025
d$delta_nmb_2025 <- wtp * d$delta_qaly - d$delta_cost_2025
stopifnot(all(is.finite(d$delta_nmb_2025)),
          max(abs((d$mean_nmb_2025 - d$mean_nmb_2025[d$strategy_id == "NoScreen"]) - d$delta_nmb_2025)) < 1e-8)
prior_source <- read.csv(file.path(dirname(output_dir), "audit", "Figure7_source_data_2025.csv"))
prior_idx <- match(d$strategy_id, prior_source$strategy_id)
stopifnot(!anyNA(prior_idx), nrow(prior_source) == nrow(d),
          max(abs(d$delta_nmb_2025 - prior_source$delta_nmb_2025[prior_idx])) < 1e-8,
          max(abs(d$delta_qaly - prior_source$delta_qaly[prior_idx])) < 1e-10,
          max(abs(d$delta_cost_2025 - prior_source$delta_cost_2025[prior_idx])) < 1e-8)
best_id <- d$strategy_id[which.max(d$mean_nmb_2025)]
stopifnot(identical(best_id, "LEACH_T004000"))
best <- d[d$strategy_id == best_id, ]
fidx <- match(frontier$strategy_id, d$strategy_id)
stopifnot(max(abs(frontier$delta_cost - d$delta_cost[fidx])) < 1e-8,
          max(abs(frontier$delta_qaly - d$delta_qaly[fidx])) < 1e-10)
frontier$delta_cost_2025 <- frontier$delta_cost * cost_factor
stopifnot(all(diff(frontier$delta_qaly) > 0),
          all(diff(diff(frontier$delta_cost_2025) / diff(frontier$delta_qaly)) > 0))
d$frontier_vertex <- d$strategy_id %in% frontier$strategy_id
d$preferred_at_two_times_gdp <- d$strategy_id == best_id

# Mapping: fixed-strategy delta_qaly -> x, unchanged QALYs/person versus NoScreen;
# delta_cost * cost_factor -> y, 2025 USD/person versus NoScreen.
# No rows are excluded, aggregated or jittered. Coincident points overlap.
source_data <- d[, c("strategy_id", "meta_policy_family", "risk_threshold5", "individual_trials",
                    "cost_discounted", "cost_2025", "qalys_discounted", "delta_cost",
                    "delta_cost_2025", "delta_qaly", "mean_nmb_2025", "delta_nmb_2025",
                    "frontier_vertex", "preferred_at_two_times_gdp")]
source_data$wtp_2025_usd_per_qaly <- wtp
source_data$cost_factor_2023_to_2025_usd <- cost_factor
write.csv(source_data, file.path(audit_dir, "Figure7_source_data_2025.csv"), row.names = FALSE)
write.csv(frontier[, c("frontier_order", "strategy_id", "delta_qaly", "delta_cost_2025")],
          file.path(audit_dir, "Figure7_frontier_coordinates_2025.csv"), row.names = FALSE)

labels <- data.frame(
  strategy_id = c("NoScreen", "LEACH_T039000", "LEACH_T023000", "Guide_common10y_85",
                  "LEACH_T005000", "LEACH_T004000", "LEACH_T003000", "LEACH_T002000", "LEACH_T001500"),
  label = c("No screening", "LEACH-LC 3.90%", "LEACH-LC 2.30%", "Guideline",
            "LEACH-LC 0.50%", "LEACH-LC 0.40%", "LEACH-LC 0.30%", "LEACH-LC 0.20%", "LEACH-LC 0.15%"),
  label_x = c(-0.00010, 0.00255, 0.00580, 0.00200, 0.01260, 0.01175, 0.01290, 0.01380, 0.01470),
  label_y = c(-40, -40, -40, 145, 153, 307, 365, 425, 491),
  line_x = c(-0.00007, 0.00242, 0.00520, 0.00265, 0.01238, 0.01236, 0.01335, 0.01425, 0.01515),
  line_y = c(-22, -22, 24, 119, 181, 279, 329, 385, 447))
lidx <- match(labels$strategy_id, d$strategy_id)
stopifnot(!anyNA(lidx))
labels$x <- d$delta_qaly[lidx]
labels$y <- d$delta_cost_2025[lidx]
labels$delta_nmb_2025 <- d$delta_nmb_2025[lidx]
labels$mean_nmb_2025 <- d$mean_nmb_2025[lidx]
labels$nmb_label <- paste0("\u0394NMB ", ifelse(labels$delta_nmb_2025 > 0, "+", ""),
                           sprintf("$%.2f", labels$delta_nmb_2025))
labels$preferred <- labels$strategy_id == best_id
labels$fontface <- ifelse(labels$preferred, "bold", "plain")
labels$line_y <- labels$label_y + ifelse(labels$y > labels$label_y, 30, -30)
write.csv(labels, file.path(audit_dir, "Figure7_annotation_positions.csv"), row.names = FALSE)

legend_levels <- c("LEACH-LC thresholds", "Guideline", "No screening", "Highest mean NMB")
colors <- setNames(c("#195C9F", "#42949E", "#272727", "#B8860B"), legend_levels)
shapes <- setNames(c(16, 15, 4, 21), legend_levels)
d$visual_group <- ifelse(d$meta_policy_family == "LEACH", legend_levels[1],
                         ifelse(d$strategy_id == "Guide_common10y_85", legend_levels[2], legend_levels[3]))
stopifnot(all(table(d$visual_group) == c(1, 133, 1)[match(names(table(d$visual_group)), c("Guideline", "LEACH-LC thresholds", "No screening"))]))
p <- ggplot(d, aes(x = delta_qaly, y = delta_cost_2025)) +
  geom_hline(yintercept = 0, colour = "#C8C8C8", linewidth = 0.25) +
  annotate("segment", x = 0, xend = 0, y = 0, yend = 650, colour = "#C8C8C8", linewidth = 0.25) +
  geom_path(data = frontier, aes(x = delta_qaly, y = delta_cost_2025, linetype = "Efficiency frontier"),
            inherit.aes = FALSE, colour = "#272727", linewidth = 0.50) +
  geom_point(data = d[d$meta_policy_family == "LEACH", ], aes(colour = visual_group, shape = visual_group),
             size = 1.65, alpha = 0.72) +
  geom_point(data = d[d$meta_policy_family != "LEACH", ], aes(colour = visual_group, shape = visual_group),
             size = 2.6, stroke = 0.70) +
  geom_point(data = best, aes(x = delta_qaly, y = delta_cost_2025, colour = legend_levels[4], shape = legend_levels[4]),
             inherit.aes = FALSE, size = 4.2, stroke = 0.95, fill = NA) +
  geom_segment(data = labels, aes(x = x, y = y, xend = line_x, yend = line_y),
               inherit.aes = FALSE, colour = "#888888", linewidth = 0.25) +
  geom_text(data = labels, aes(x = label_x, y = label_y + 10, label = label, fontface = fontface), inherit.aes = FALSE,
            colour = "#272727", family = font_family, size = 8 / .pt) +
  geom_text(data = labels, aes(x = label_x, y = label_y - 10, label = nmb_label, fontface = fontface), inherit.aes = FALSE,
            colour = "#272727", family = font_family, size = 7.5 / .pt) +
  annotate("text", x = 0.00045, y = 625, hjust = 0, vjust = 1,
           label = "\u0394NMB: 2025 USD per person, versus no screening\nWTP = US$27,906 per QALY",
           colour = "#444444", family = font_family, size = 8 / .pt, lineheight = 1.2) +
  scale_colour_manual(values = colors, limits = legend_levels, breaks = legend_levels[c(1, 2, 4)], drop = FALSE, name = NULL) +
  scale_shape_manual(values = shapes, limits = legend_levels, breaks = legend_levels[c(1, 2, 4)], drop = FALSE, name = NULL) +
  scale_linetype_manual(values = c("Efficiency frontier" = "solid"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 0.015, by = 0.005), labels = function(x) sprintf("%.3f", x),
                     limits = c(-0.0015, 0.0180), expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = seq(0, 600, by = 100), limits = c(-90, 650), expand = expansion(mult = 0)) +
  labs(title = NULL, x = "Incremental QALYs per person",
       y = "Incremental cost (2025 USD per person)") +
  theme_classic(base_size = 9, base_family = font_family) +
  theme(plot.title = element_blank(),
        axis.title = element_text(size = 9, face = "bold"), axis.text = element_text(size = 8, colour = "#272727"),
        axis.title.x = element_text(margin = margin(t = 8)), axis.title.y = element_text(margin = margin(r = 8)),
        axis.line = element_line(linewidth = 0.35), axis.ticks = element_line(linewidth = 0.30),
        axis.ticks.length = grid::unit(3, "pt"), legend.position = "top", legend.box = "vertical",
        legend.text = element_text(size = 8), legend.key.width = grid::unit(15, "pt"),
        legend.key.height = grid::unit(12, "pt"), legend.spacing.x = grid::unit(3, "pt"),
        legend.spacing.y = grid::unit(1.5, "pt"), legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 3, 0), legend.box.spacing = grid::unit(4, "pt"),
        plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(7, 10, 7, 7)) +
  guides(colour = guide_legend(nrow = 1, order = 1, override.aes = list(alpha = 1)),
         shape = guide_legend(nrow = 1, order = 1), linetype = guide_legend(order = 2))

built <- ggplot_build(p)
stopifnot(length(built$layout$panel_params) == 1L,
          sum(vapply(built$data[c(4, 5)], nrow, integer(1))) == nrow(d),
          !anyNA(built$data[[4]]$x), !anyNA(built$data[[4]]$y))
prefix <- file.path(output_dir, "Figure7_overall_frontier_2025_with_NMB")
w <- width_mm / 25.4
h <- height_mm / 25.4
grDevices::cairo_pdf(paste0(prefix, ".pdf"), width = w, height = h, family = font_family)
print(p)
invisible(dev.off())
svglite::svglite(paste0(prefix, ".svg"), width = w, height = h, bg = "white")
print(p)
invisible(dev.off())
ragg::agg_tiff(paste0(prefix, ".tiff"), width = width_mm, height = height_mm, units = "mm", res = dpi,
               compression = "lzw", background = "white")
print(p)
invisible(dev.off())
ragg::agg_png(paste0(prefix, ".png"), width = width_mm, height = height_mm, units = "mm", res = 300, background = "white")
print(p)
invisible(dev.off())

caption <- paste0(
  "Figure 7. Cost-effectiveness frontier of lung cancer screening strategies in the overall population.\n\n",
  "Points show mean discounted incremental costs and quality-adjusted life-years (QALYs) per initially simulated individual, ",
  "relative to no screening. All 135 evaluated strategies are plotted, including 133 LEACH-LC risk-threshold strategies, ",
  "the guideline comparator and no screening; strategies with identical coordinates overlap. Blue circles denote LEACH-LC strategies, ",
  "the teal square denotes guideline-based screening, and the black cross denotes no screening. The black line connects the ",
  "cost-effectiveness frontier. The nine labelled strategies show incremental net monetary benefit (\u0394NMB) relative to no screening, ",
  "calculated as WTP multiplied by incremental QALYs minus incremental cost, in 2025 US dollars per person. ",
  "Using the same reference preserves the ranking by absolute NMB. LEACH-LC labels indicate five-year risk thresholds. ",
  "The gold outline and bold label mark the 0.40% candidate ",
  "with the highest mean net monetary benefit at US$27,906 per QALY, corresponding to twice China's 2025 GDP per capita. ",
  "Its \u0394NMB is US$108.68 per person, compared with US$108.22 for 0.30% and US$40.50 for the guideline. ",
  "Costs and QALYs were discounted at 5% annually. Each strategy used 10,000 first-order ",
  "microsimulation trials drawn from validation participants aged 18 to <85 years. Screening strategies offered up to 10 annual screening ",
  "rounds, stopping at lung cancer diagnosis, death or age 85. Economic follow-up continued until death or age 85. ",
  "The figure displays fixed-parameter simulation means.\n")
writeLines(caption, file.path(audit_dir, "Figure7_caption_2025.txt"), useBytes = TRUE)
svg_txt <- paste(readLines(paste0(prefix, ".svg"), warn = FALSE), collapse = "\n")
stopifnot(grepl("<text", svg_txt, fixed = TRUE), !grepl("<image", svg_txt, fixed = TRUE))
ti <- magick::image_info(magick::image_read(paste0(prefix, ".tiff")))
pi <- magick::image_info(magick::image_read(paste0(prefix, ".png")))
stopifnot(abs(ti$width - width_mm / 25.4 * dpi) < 1,
          abs(ti$height - height_mm / 25.4 * dpi) < 1,
          file.info(paste0(prefix, ".png"))$size < 1024^2)
qa <- list(status = "rendered_automated_and_visual_audits_pending", reuse_level = "structural_adaptation",
  figure_contract = list(archetype = "single_quantitative_panel", role = "cost_effectiveness_comparison",
    conclusion = "0.40% maximizes mean NMB at the two-times-2025-GDP benchmark among evaluated strategies",
    width_mm = width_mm, height_mm = height_mm, dpi = dpi, backend = "R",
    uncertainty = "fixed_parameter_first_order_means_without_intervals", alignment = "not_applicable_single_panel"),
  input = list(strategies_sha256 = sha(source_file), frontier_sha256 = sha(frontier_file)),
  data_checks = list(input_rows = nrow(d), plotted_rows = 135, excluded_rows = 0,
    unique_coordinates = length(unique(d$coordinate_group)), frontier_vertices = nrow(frontier),
    cost_factor = cost_factor, wtp_2025_usd_per_qaly = wtp, preferred_strategy_id = best_id,
    qaly_coordinates_unchanged = TRUE, delta_reference = "NoScreen", no_jitter_or_aggregation = TRUE,
    nmb_annotated_rows = nrow(labels), nmb_formula = "WTP * delta_qaly - delta_cost_2025",
    nmb_source_agreement_max_abs = max(abs(d$delta_nmb_2025 - prior_source$delta_nmb_2025[prior_idx])),
    preferred_delta_nmb = best$delta_nmb_2025,
    runner_up_strategy_id = d$strategy_id[order(d$delta_nmb_2025, decreasing = TRUE)[2]],
    margin_over_runner_up = diff(sort(d$delta_nmb_2025, decreasing = TRUE)[2:1])),
  exports = list(svg_editable_text = TRUE, svg_embedded_images = FALSE, tiff_pixels = c(ti$width, ti$height),
    png_pixels = c(pi$width, pi$height), png_bytes = file.info(paste0(prefix, ".png"))$size,
    text_target_pt = 8, nmb_text_pt = 7.5, axis_title_pt = 9, title_removed = TRUE, no_screening_legend_removed = TRUE),
  outputs = lapply(paste0(prefix, c(".pdf", ".svg", ".tiff", ".png")), function(f)
    list(name = basename(f), bytes = file.info(f)$size, sha256 = sha(f))))
jsonlite::write_json(qa, file.path(audit_dir, "Figure7_data_export_QA.json"), pretty = TRUE, auto_unbox = TRUE, digits = NA)
cat("Rendered ", nrow(d), " strategies; preferred strategy: ", best_id, "\n", sep = "")
cat("PDF/SVG/TIFF/PNG prefix: ", prefix, "\n", sep = "")
