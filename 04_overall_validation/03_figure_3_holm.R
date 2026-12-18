library(ggplot2)

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
folder <- dirname(normalizePath(script))
roc <- readRDS(file.path(folder, "roc_R0p125_results.rds"))
main_file <- file.path(folder, "main_analysis_R0p125_results.rds")
stopifnot(unname(tools::md5sum(main_file)) %in% unname(roc$metadata$input_md5))
main <- readRDS(main_file)
stopifnot(identical(roc$metadata$bootstrap_repeats, 1000L),
          identical(main$metadata$bootstrap_repeats, roc$metadata$bootstrap_repeats))
paired <- subset(main$comparisons, Metric == "AUC_5y")
stats <- roc$auc_summary
stopifnot(setequal(paired$Comparator, setdiff(stats$Model, "LEACH-LC")),
          nrow(paired) == 6L, all(paired$P_Holm < .001))
models <- stats$Model
number <- function(value, digits = 3L) {
  formatC(value, format = "f", digits = digits, decimal.mark = ".")
}
stats$label <- ifelse(models == "LLPincidence", "LLPi", models)
stats$auc <- paste0(number(stats$Estimate), ifelse(models %in% paired$Comparator, "*", ""))
stats$ci <- paste(number(stats$Lower_95), "to", number(stats$Upper_95))
stats$row <- seq(.39, .075, length.out = length(models))
points <- roc$roc_points
plot <- ggplot() +
  geom_abline(slope = 1, intercept = 0, colour = "#999999", linetype = "dashed", linewidth = .45) +
  geom_path(data = subset(points, Model != "LEACH-LC"),
            aes(False_positive_rate, Sensitivity, colour = Model, group = Model), linewidth = .65, lineend = "round") +
  geom_path(data = subset(points, Model == "LEACH-LC"),
            aes(False_positive_rate, Sensitivity, colour = Model), linewidth = .95, lineend = "round") +
  annotate("rect", xmin = .29, xmax = .995, ymin = .04, ymax = .475, fill = "white", colour = NA) +
  annotate("text", x = c(.47, .655, .854), y = .445, label = c("Model", "AUC", "95% CI"),
           fontface = "bold", family = "Arial", size = 3.5) +
  annotate("segment", x = c(.58, .735), xend = c(.58, .735), y = .415, yend = .055,
           colour = "#B3B3B3", linewidth = .25) +
  geom_segment(data = stats, aes(x = .31, xend = .37, y = row, yend = row, colour = Model), linewidth = .85) +
  geom_text(data = stats, aes(x = .39, y = row, label = label), hjust = 0, family = "Arial", size = 3.4) +
  geom_text(data = stats, aes(x = .655, y = row, label = auc), family = "Arial", size = 3.4) +
  geom_text(data = stats, aes(x = .854, y = row, label = ci), family = "Arial", size = 3.4) +
  scale_colour_manual(values = roc$metadata$colours, guide = "none") +
  scale_x_continuous(breaks = seq(0, 1, .25), labels = function(value) number(value, 2)) +
  scale_y_continuous(breaks = seq(0, 1, .25), labels = function(value) number(value, 2)) +
  coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
  labs(x = "1 \u2212 Specificity", y = "Sensitivity") +
  theme_classic(base_family = "Arial", base_size = 11) +
  theme(axis.text = element_text(size = 10.5, colour = "black"), axis.title = element_text(size = 12, face = "bold"),
        axis.title.x = element_text(margin = margin(t = 6)), axis.title.y = element_text(margin = margin(r = 6)),
        axis.line = element_line(linewidth = .5), axis.ticks = element_line(linewidth = .4), plot.margin = margin(8, 18, 8, 8))
ggsave(file.path(folder, "fig_roc_R0p125_Holm_700dpi.tiff"), plot = plot, device = ragg::agg_tiff,
       width = 170, height = 170, units = "mm", dpi = 700, compression = "lzw", bg = "white")
