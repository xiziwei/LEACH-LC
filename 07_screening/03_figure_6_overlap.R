# Four NNS-matched eligibility groups in the R0.125 validation cohort.
# Adapted from StatsVisual-Skill's Survival Plot with Risk Table template.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop('Usage: Rscript plot_nns_overlap_km.R <project_dir> <data_file> <results_file> <figure_name>')
}
project_dir <- normalizePath(args[1], winslash = '/', mustWork = TRUE)
data_file <- normalizePath(args[2], winslash = '/', mustWork = TRUE)
results_file <- normalizePath(args[3], winslash = '/', mustWork = TRUE)
figure_name <- args[4]
workspace_root <- normalizePath(file.path(project_dir, '../../..'), winslash = '/', mustWork = TRUE)
skill_dir <- 'C:/Users/USER/.codex/skills/StatsVisual-Skill'
for (folder in c('R', 'data', 'figures', 'qa')) {
  dir.create(file.path(project_dir, folder), recursive = TRUE, showWarnings = FALSE)
}
source(file.path(skill_dir, 'scripts/setup_r_library.R'))
# Read existing skill libraries; keep all package-library writes in the workspace.
existing_libraries <- rmg_library_candidates(project_dir, skill_dir)
.libPaths(unique(c(existing_libraries[dir.exists(existing_libraries)], .libPaths())))
rmg_repo_root <- function(skill_dir = NULL) workspace_root
rmg_prepare_library(project_dir, skill_dir)
rmg_ensure_packages(c('survival', 'survminer', 'ggplot2', 'cowplot', 'scales', 'ragg', 'svglite'),
                    project_dir = project_dir, skill_dir = skill_dir)
library(survival)
library(ggplot2)
library(cowplot)
cowplot::set_null_device('agg')
source(file.path(skill_dir, 'assets/theme_medical_graphics.R'))
source(file.path(skill_dir, 'scripts/export_publication_figures.R'))

d <- as.data.frame(readRDS(data_file))
a <- readRDS(results_file)
required <- c('ELWF', 'follow_up_5y', 'lung_cancer_5y', 'age', 'cpd',
              'year_smoked', 'smoking_status', 'years_quit', 'fqz', 'mz', 'copd')
stopifnot(all(required %in% names(d)))
threshold <- subset(a$thresholds, Scenario == 'NNS matched' & Model == 'LEACH-LC')
stopifnot(nrow(threshold) == 1L, threshold$Field == 'ELWF')
guideline <- with(d, age >= 50 &
  ((cpd * year_smoked / 20 >= 20 &
    (smoking_status == 2 | (smoking_status == 1 & years_quit <= 15))) |
     fqz == 1 | mz == 1 | copd == 1))
guideline_na <- sum(is.na(guideline))
guideline[is.na(guideline)] <- FALSE
leach <- d[[threshold$Field]] >= threshold$Threshold
group_levels <- c('Both positive', 'LEACH-LC only', 'Guideline only', 'Both negative')
d$group <- factor(ifelse(guideline & leach, group_levels[1],
  ifelse(leach, group_levels[2], ifelse(guideline, group_levels[3], group_levels[4]))),
  levels = group_levels)
stopifnot(!anyNA(d[c('group', 'follow_up_5y', 'lung_cancer_5y', 'ELWF')]),
          all(is.finite(d$follow_up_5y)), all(d$follow_up_5y > 0 & d$follow_up_5y <= 5),
          all(d$lung_cancer_5y %in% c(0L, 1L)),
          nrow(d) == 388858L, sum(d$lung_cancer_5y) == 1398L)
source_point <- subset(a$point, Scenario == 'NNS matched')
for (model in c('LEACH-LC', 'Criteria')) {
  selected <- if (model == 'LEACH-LC') leach else guideline
  expected <- source_point[source_point$Model == model, ]
  fit_check <- survfit(Surv(follow_up_5y, lung_cancer_5y) ~ 1,
                      data = d[selected, ], conf.type = 'log-log')
  risk_check <- 1 - summary(fit_check, times = 5, extend = FALSE)$surv
  stopifnot(sum(selected) == expected$N_selected,
            sum(d$lung_cancer_5y[selected]) == expected$Observed_cases_selected,
            abs(risk_check - expected$KM_risk) < 1e-12)
}

fit <- survfit(Surv(follow_up_5y, lung_cancer_5y) ~ group,
               data = d, conf.type = 'log-log')
end <- summary(fit, times = 5, extend = FALSE)
summary_5y <- data.frame(
  group = sub('^group=', '', as.character(end$strata)),
  N = as.integer(table(d$group)),
  observed_events_5y = as.integer(tapply(d$lung_cancer_5y, d$group, sum)),
  risk_percent = 100 * (1 - end$surv),
  lower_95_percent = 100 * (1 - end$upper),
  upper_95_percent = 100 * (1 - end$lower),
  n_at_risk_5y = end$n.risk)
stopifnot(identical(summary_5y$group, group_levels),
          sum(summary_5y$N) == nrow(d),
          sum(summary_5y$observed_events_5y) == sum(d$lung_cancer_5y))

# Retain event-time steps and the horizon; no curve extrapolation is used.
curves <- do.call(rbind, lapply(group_levels, function(g) {
  fg <- survfit(Surv(follow_up_5y, lung_cancer_5y) ~ 1,
                data = d[d$group == g, ], conf.type = 'log-log')
  times <- sort(unique(c(0, fg$time[fg$n.event > 0], 5)))
  s <- summary(fg, times = times, extend = FALSE)
  data.frame(group = g, time = s$time, risk_percent = 100 * (1 - s$surv),
             lower_95_percent = 100 * (1 - s$upper),
             upper_95_percent = 100 * (1 - s$lower))
}))
curves$group <- factor(curves$group, levels = group_levels)
curves[curves$time == 0, c('risk_percent', 'lower_95_percent', 'upper_95_percent')] <- 0
rs <- summary(fit, times = 0:5, extend = FALSE)
risk_table <- data.frame(group = sub('^group=', '', as.character(rs$strata)),
                         year = rs$time, n_at_risk = rs$n.risk)
# Independently count the observed event-free risk set immediately before each time.
risk_table$direct_count <- mapply(function(g, t) sum(d$group == g & d$follow_up_5y >= t),
                                  risk_table$group, risk_table$year)
stopifnot(all(risk_table$n_at_risk == risk_table$direct_count))
risk_table$direct_count <- NULL
for (g in group_levels) {
  cg <- curves[curves$group == g, ]
  stopifnot(all(diff(cg$risk_percent) >= -1e-12),
            abs(tail(cg$risk_percent, 1) - summary_5y$risk_percent[summary_5y$group == g]) < 1e-12)
}
write.csv(summary_5y, file.path(project_dir, 'data/summary_5y.csv'), row.names = FALSE)
write.csv(risk_table, file.path(project_dir, 'data/numbers_at_risk.csv'), row.names = FALSE)
write.csv(curves, file.path(project_dir, 'data/km_curve_coordinates.csv'), row.names = FALSE)
write.csv(threshold, file.path(project_dir, 'data/locked_threshold.csv'), row.names = FALSE)
saveRDS(list(fit = fit, summary_5y = summary_5y, risk_table = risk_table,
             threshold = threshold), file.path(project_dir, 'data/km_results.rds'))

# Duplicate each change time so confidence bands also follow a step function.
band_data <- do.call(rbind, lapply(split(curves, curves$group), function(z) {
  n <- nrow(z)
  out <- z[rep(seq_len(n), each = 2), ]
  out$time <- as.vector(rbind(z$time, c(z$time[-1], tail(z$time, 1))))
  out
}))
palette <- rmg_palette(4, 'nature')
colours <- setNames(c(palette[1], palette[4], palette[3], '#666666'), group_levels)
line_types <- setNames(rep('solid', length(group_levels)), group_levels)
font <- 'Arial'
tick_pt <- 10.5
text_mm <- tick_pt / (72.27 / 25.4)
endpoint_labels <- summary_5y
endpoint_labels$label <- sprintf('%.2f%%', endpoint_labels$risk_percent)
endpoint_labels$group <- factor(endpoint_labels$group, levels = group_levels)

main <- ggplot(curves, aes(time, risk_percent, colour = group, linetype = group)) +
  geom_ribbon(data = band_data, aes(ymin = lower_95_percent, ymax = upper_95_percent,
    fill = group), alpha = 0.13, colour = NA, linetype = 0, show.legend = FALSE) +
  geom_step(linewidth = 0.70, direction = 'hv') +
  geom_point(data = endpoint_labels, aes(x = 5, y = risk_percent),
             inherit.aes = FALSE, colour = unname(colours), size = 1.4) +
  geom_text(data = endpoint_labels,
            aes(x = 5.09, y = risk_percent, label = label, colour = group),
            inherit.aes = FALSE, hjust = 0, size = text_mm, family = font,
            show.legend = FALSE) +
  scale_colour_manual(values = colours, breaks = group_levels, name = NULL) +
  scale_fill_manual(values = colours, guide = 'none') +
  scale_linetype_manual(values = line_types, breaks = group_levels, name = NULL) +
  scale_x_continuous(breaks = 0:5, expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(0, 3.5, 0.5), limits = c(0, 3.5),
                     labels = function(x) sprintf('%.1f', x), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 5), clip = 'off') +
  labs(x = 'Follow-up (years)', y = 'Cumulative lung cancer risk (%)') +
  rmg_theme('nature', base_size = tick_pt, base_family = font) +
  theme(panel.grid = element_blank(), axis.line = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35),
        axis.title = element_text(size = 11.5, face = 'bold'),
        axis.title.x = element_text(margin = margin(t = 7)),
        axis.title.y = element_text(margin = margin(r = 7)),
        axis.text = element_text(size = tick_pt, colour = '#222222'),
        legend.position = 'top', legend.justification = 'center',
        legend.text = element_text(size = tick_pt),
        legend.key.width = grid::unit(24, 'pt'),
        legend.margin = margin(0, 0, 6, 0),
        plot.margin = margin(8, 48, 2, 10)) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE),
         linetype = guide_legend(nrow = 2, byrow = TRUE))

risk_table$group <- factor(risk_table$group, levels = group_levels)
risk_table$row <- 5 - as.numeric(risk_table$group)
group_labels <- data.frame(group = factor(group_levels, levels = group_levels), row = 4:1)
label_anchor <- -1.43
risk_plot <- ggplot(risk_table, aes(year, row)) +
  geom_text(aes(label = format(n_at_risk, big.mark = ',', trim = TRUE)),
            size = text_mm, family = font, colour = '#222222') +
  geom_text(data = group_labels, aes(x = label_anchor, y = row, label = group, colour = group),
            inherit.aes = FALSE, hjust = 0, size = text_mm, family = font) +
  annotate('text', x = label_anchor, y = 5.12, label = 'Number at risk',
            hjust = 0, size = 11.5 / (72.27 / 25.4), fontface = 'bold', family = font) +
  scale_colour_manual(values = colours, guide = 'none') +
  scale_x_continuous(breaks = 0:5, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.55, 5.65), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 5), clip = 'off') +
  theme_void(base_family = font) +
  theme(plot.margin = margin(0, 48, 5, 110),
        plot.background = element_rect(fill = 'white', colour = NA))

# Measure text on a device with native Arial support before composing the panels.
ragg::agg_png(file.path(project_dir, 'qa/layout_measurement.png'),
             width = 7.3, height = 5.6, units = 'in', res = 100, background = 'white')
figure <- cowplot::plot_grid(main, risk_plot, ncol = 1, align = 'v', axis = 'lr',
                            rel_heights = c(0.76, 0.24)) +
  theme(plot.background = element_rect(fill = 'white', colour = NA))
print(figure)
invisible(dev.off())
export_publication_figures(figure, file.path(project_dir, 'figures'), figure_name,
                           width = 7.3, height = 5.6, dpi = 700,
                           project_dir = project_dir, skill_dir = NULL)
files <- file.path(project_dir, 'figures', paste0(figure_name,
                    c('.pdf', '.svg', '_700dpi.tiff', '_web.png')))
stopifnot(all(file.exists(files)), all(file.info(files)$size > 0),
          file.info(tail(files, 1))$size < 1024^2)
svg <- readLines(files[2], warn = FALSE)
stopifnot(any(grepl('<text', svg, fixed = TRUE)))
notes <- c(
  'Figure S4: NNS-matched eligibility overlap, R0.125 validation cohort.',
  paste('Source data:', data_file), paste('Source analysis:', results_file),
  paste('Source MD5:', paste(tools::md5sum(c(data_file, results_file)), collapse = '; ')),
  sprintf('Locked LEACH-LC threshold: %.17g (%.9f%%).', threshold$Threshold, 100 * threshold$Threshold),
  sprintf('N = %s; five-year observed lung cancer events = %s; unresolved guideline status = %s.',
          nrow(d), sum(d$lung_cancer_5y), guideline_na),
  'Estimator: 1 - Kaplan-Meier survival; Greenwood log-log pointwise 95% confidence intervals.',
  'Existing follow_up_5y and lung_cancer_5y fields are used unchanged; death is censored.',
  'NNS matching was performed in the reference cohort; the locked cutoff is applied to validation.',
  'Censor marks are omitted because of dense censoring in this large cohort; annual risk sets are shown.',
  'All four groups use the same absolute risk scale, with direct endpoint labels for the low-risk group.',
  'Checks passed: source strategy counts/events/KM; disjoint exhaustive groups; direct risk-set counts;',
  'monotonic curves; exact endpoint labels; complete four-format exports; editable SVG text.',
  'No pairwise statistical test or hazard ratio is displayed.',
  'Export: Nature style; Arial 10.5 pt; 7.3 x 5.6 inches; TIFF 700 dpi; PNG 300 dpi.',
  capture.output(print(summary_5y, row.names = FALSE)),
  capture.output(sessionInfo()))
writeLines(notes, file.path(project_dir, 'qa/analysis_and_export_checks.txt'))
print(summary_5y, row.names = FALSE)
cat('\nAll numerical and export checks passed.\n')
if (length(warnings())) {
  writeLines(unique(names(warnings())), file.path(project_dir, 'qa/r_warnings.txt'))
} else {
  writeLines('No plotting warnings.', file.path(project_dir, 'qa/r_warnings.txt'))
}
