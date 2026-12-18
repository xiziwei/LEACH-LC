# Reproduce Table 1 from the exact RDS snapshots used in the main analysis.
# No participant-level records are exported and no source RDS is modified.
options(stringsAsFactors = FALSE, scipen = 999)
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Package jsonlite is required.")
project <- "D:/STUDY/LEACH_LC/validation/code"
folder <- file.path(project, "data_split/table1_20260924_setup")
out <- file.path(folder, "output")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sources <- c(reference = "leach/train_data_new.rds",
             validation = "leach/test_data_new.rds")
fields <- c("idcard", "age", "gender", "bmi", "edu", "smoking_status",
            "year_smoked", "years_quit", "cpd", "packyear", "copd", "mz",
            "fqz", "dm", "ca", "follow_up_5y", "lung_cancer_5y",
            "follow_up_days", "follow_up_years", "event", "setup_time", "record_time", "fup_end",
            "lung_ca_date", "death_date")
dat <- lapply(sources, function(p) {
  d <- readRDS(file.path(project, p))
  stopifnot(all(fields %in% names(d)), nrow(d) == 388858L,
            !anyNA(d$idcard), !anyDuplicated(d$idcard),
            all(d$split_group == ifelse(grepl("train_data", p), "train", "test")))
  d[, fields]
})
stopifnot(length(intersect(dat$reference$idcard, dat$validation$idcard)) == 0,
          sum(dat$reference$lung_cancer_5y) == 1381,
          sum(dat$validation$lung_cancer_5y) == 1398)

# Verify the updated splits against data7_new, matching subjects by ID.
crosschecks <- lapply(seq_along(dat), function(i) {
  p <- "data_preparation/data7_new.rds"
  upstream <- readRDS(file.path(project, p))
  stopifnot(!anyDuplicated(upstream$idcard), all(dat[[i]]$idcard %in% upstream$idcard))
  upstream <- upstream[match(dat[[i]]$idcard, upstream$idcard), fields]
  same <- vapply(fields, function(v) isTRUE(all.equal(dat[[i]][[v]], upstream[[v]], check.attributes = FALSE)), logical(1))
  stopifnot(all(same))
  data.frame(cohort = names(dat)[i], upstream = p, compared_fields = length(fields), all_equal = all(same))
})

for (i in seq_along(dat)) {
  d <- dat[[i]]
  d$packyear_num <- suppressWarnings(as.numeric(d$packyear))
  stopifnot(!any(is.na(d$packyear_num) & !is.na(d$packyear)),
            !anyNA(d$follow_up_5y), !anyNA(d$lung_cancer_5y),
            all(d$follow_up_5y > 0 & d$follow_up_5y <= 5),
            all(d$lung_cancer_5y %in% 0:1),
            all(abs(d$follow_up_5y - pmin(d$follow_up_years, 5)) < 1e-8),
            all(d$lung_cancer_5y == as.integer(d$event == 1 & d$follow_up_years <= 5)))
  # Table 1 uses recalculated smoking exposure and full follow-up from setup.
  d$packyears_recalculated <- ifelse(d$smoking_status == 0, 0,
                                   d$cpd * d$year_smoked / 20)
  d$follow_up_setup_years <- as.numeric(as.Date(d$fup_end) - as.Date(d$setup_time)) / 365.25
  stopifnot(all(abs(d$follow_up_years - d$follow_up_setup_years) < 1e-10),
            all(d$follow_up_days == as.numeric(as.Date(d$fup_end) - as.Date(d$setup_time))))
  lc_date <- as.Date(d$lung_ca_date)
  death_date <- as.Date(d$death_date)
  admin_end <- as.Date("2025-12-31")
  full_event <- !is.na(lc_date) & lc_date > as.Date(d$setup_time) &
                lc_date <= admin_end & (is.na(death_date) | lc_date <= death_date)
  expected_end <- as.Date(ifelse(full_event, as.numeric(lc_date),
                            pmin(as.numeric(death_date), as.numeric(admin_end), na.rm = TRUE)),
                         origin = "1970-01-01")
  stopifnot(!anyNA(d$packyears_recalculated), all(is.finite(d$packyears_recalculated)),
            all(d$packyears_recalculated >= 0), !anyNA(d$follow_up_setup_years),
            all(is.finite(d$follow_up_setup_years)), all(d$follow_up_setup_years > 0),
            all(d$event %in% 0:1), all(full_event == d$event),
            all(expected_end == as.Date(d$fup_end)))
  for (v in c("gender", "copd", "mz", "fqz", "dm", "ca")) stopifnot(all(d[[v]] %in% 0:1))
  stopifnot(all(d$smoking_status %in% 0:2), all(d$edu %in% c(0, 1, 2, 5, 6)),
            !anyNA(d$age), all(d$age >= 18), !anyNA(d$bmi))
  # Recover initiation age from the same baseline smoking variables used by the models.
  d$age_start <- ifelse(d$smoking_status == 0, NA_real_,
                       d$age - d$year_smoked - ifelse(d$smoking_status == 1, d$years_quit, 0))
  d$age_group <- cut(d$age, c(18, 30, 40, 50, 60, 70, 80, Inf), right = FALSE,
                     labels = c("18-29", "30-39", "40-49", "50-59", "60-69", "70-79", "80+"))
  d$education <- ifelse(d$edu %in% c(0, 1), "Less than high school",
                  ifelse(d$edu == 2, "High school or equivalent",
                    ifelse(d$edu == 5, "College or university", "Postgraduate")))
  stopifnot(!anyNA(d$age_group), !anyNA(d$education))
  dat[[i]] <- d
}
overall <- rbind(dat$reference, dat$validation)
groups <- c(list(Overall = overall), setNames(dat, c("Local reference cohort", "Validation cohort")))
n <- vapply(groups, nrow, integer(1))
fmt <- function(x, digits = 0) formatC(x, format = "f", digits = digits, big.mark = ",")
rows <- list(); detail <- list()
add <- function(label, kind = "data", fun = NULL, key = label, indent = FALSE) {
  values <- if (is.null(fun)) rep("", 3) else vapply(seq_along(groups), function(i) {
    z <- fun(groups[[i]])
    if (!is.null(z$detail)) detail[[length(detail) + 1L]] <<- c(list(row = key, cohort = names(groups)[i]), z$detail)
    z$text
  }, character(1))
  rows[[length(rows) + 1L]] <<- list(label = label, kind = kind, indent = indent, values = unname(values))
}
continuous <- function(v, subset = function(d) rep(TRUE, nrow(d)), digits = 1) {
  force(v); force(subset); force(digits)
  function(d) {
    x <- d[[v]][subset(d)]; observed <- x[!is.na(x)]
    stopifnot(length(observed) > 0, all(is.finite(observed)))
    q <- quantile(observed, c(.25, .5, .75), names = FALSE, type = 7)
    list(text = paste0(fmt(q[2], digits), " (", fmt(q[1], digits), "\u2013", fmt(q[3], digits), ")"),
         detail = list(source_field = v, eligible_n = length(x), nonmissing_n = length(observed), missing_n = sum(is.na(x)), q1 = q[1], median = q[2], q3 = q[3]))
  }
}
categorical <- function(v, level) {
  force(v); force(level)
  function(d) {
    count <- sum(d[[v]] == level, na.rm = TRUE)
    list(text = paste0(fmt(count), " (", fmt(100 * count / nrow(d), 1), ")"),
         detail = list(source_field = v, category = as.character(level), count = count, denominator = nrow(d), percent = 100 * count / nrow(d), missing_n = sum(is.na(d[[v]]))))
  }
}
ever <- function(d) d$smoking_status %in% c(1, 2)
former <- function(d) d$smoking_status == 1
add("Demographic characteristics", "section")
add("Age, years", fun = continuous("age"))
add("Age group, years", "label")
for (lev in levels(overall$age_group)) add(ifelse(lev == "80+", "\u226580", gsub("-", "\u2013", lev)), fun = categorical("age_group", lev), key = paste0("age_", lev), indent = TRUE)
add("Sex", "label")
add("Male", fun = categorical("gender", 0), indent = TRUE)
add("Female", fun = categorical("gender", 1), indent = TRUE)
add("BMI, kg/m\u00b2", fun = continuous("bmi"))
add("Education", "label")
for (lev in c("Less than high school", "High school or equivalent", "College or university", "Postgraduate")) add(lev, fun = categorical("education", lev), indent = TRUE)
add("Smoking characteristics", "section")
add("Smoking status", "label")
for (j in 0:2) add(c("Never", "Former", "Current")[j + 1], fun = categorical("smoking_status", j), key = paste0("smoking_", j), indent = TRUE)
add("Age at smoking initiation, years [a]", fun = continuous("age_start", ever))
add("Smoking duration, years [a]", fun = continuous("year_smoked", ever))
add("Cigarettes per day [a]", fun = continuous("cpd", ever))
add("Pack-years [a]", fun = continuous("packyears_recalculated", ever))
add("Years since quitting [b]", fun = continuous("years_quit", former))
add("Medical history [c]", "section")
for (v in c(copd = "COPD", mz = "Chronic bronchitis", fqz = "Emphysema", dm = "Diabetes mellitus", ca = "Previous cancer")) {
  field <- names(c(copd = "COPD", mz = "Chronic bronchitis", fqz = "Emphysema", dm = "Diabetes mellitus", ca = "Previous cancer"))[match(v, c("COPD", "Chronic bronchitis", "Emphysema", "Diabetes mellitus", "Previous cancer"))]
  add(v, fun = categorical(field, 1))
}
add("Follow-up and outcomes [d]", "section")
add("Follow-up duration, years", fun = continuous("follow_up_setup_years"))
add("Total person-years", fun = function(d) list(text = fmt(sum(d$follow_up_setup_years), 1), detail = list(source_field = "follow_up_setup_years", value = sum(d$follow_up_setup_years))))
add("Incident lung cancer, n", fun = function(d) list(text = fmt(sum(d$event)), detail = list(source_field = "event", value = sum(d$event))))
add("Incidence per 100,000 person-years", fun = function(d) {
  rate <- 1e5 * sum(d$event) / sum(d$follow_up_setup_years)
  list(text = fmt(rate, 2), detail = list(cases = sum(d$event), person_years = sum(d$follow_up_setup_years), value = rate))
})
footnotes <- c(
  "Data are n (%) or median (IQR), unless otherwise stated. Percentages use the total number in each column. No additional imputation was performed. All displayed variables are complete within their applicable subgroups in the supplied analytical datasets.",
  "[a] Calculated among ever-smokers (former and current smokers). Pack-years were recalculated as cigarettes per day multiplied by smoking duration in years, divided by 20. Age at smoking initiation was derived from age, smoking duration and, for former smokers, years since quitting. [b] Calculated among former smokers only.",
  "[c] Recorded history; absence of a recorded diagnosis was coded as no history in the source data. [d] Follow-up began at cohort entry (setup_time) and ended at lung cancer diagnosis, death or 31 December 2025, whichever occurred first, without truncation at 5 years. Follow-up years were calculated as elapsed days divided by 365.25. Cases and incidence rates cover this full follow-up period. BMI=body-mass index; COPD=chronic obstructive pulmonary disease; IQR=interquartile range."
)
# A complete numerical audit makes display rounding and denominators reproducible.
missing_detail <- vapply(detail, function(x) if (is.null(x$missing_n)) 0L else as.integer(x$missing_n), integer(1))
stopifnot(all(missing_detail == 0))
table <- data.frame(Characteristic = vapply(rows, `[[`, character(1), "label"))
for (i in 1:3) table[[paste0(names(groups)[i], " (n=", fmt(n[i]), ")")]] <- vapply(rows, function(r) r$values[i], character(1))
write.csv(table, file.path(out, "Table1.csv"), row.names = FALSE, fileEncoding = "UTF-8")
manifest <- data.frame(source = unname(sources), bytes = file.info(file.path(project, sources))$size,
                       modified = as.character(file.info(file.path(project, sources))$mtime),
                       md5 = unname(tools::md5sum(file.path(project, sources))), n = n[-1])
audit <- lapply(groups, function(d) list(
  n = nrow(d), unique_ids = length(unique(d$idcard)), cases_5y = sum(d$lung_cancer_5y),
  person_years_5y = sum(d$follow_up_5y), cases_full_followup = sum(d$event),
  person_years_full_followup = sum(d$follow_up_setup_years),
  followup_setup_min = min(d$follow_up_setup_years), followup_setup_max = max(d$follow_up_setup_years),
  full_followup_event_date_check_passed = TRUE, full_followup_end_date_check_passed = TRUE,
  age_min = min(d$age), age_max = max(d$age),
  age_over_85 = sum(d$age > 85), age_at_least_86 = sum(d$age >= 86),
  ever_smokers = sum(ever(d)), former_smokers = sum(former(d)),
  initiation_outside_0_age = sum(d$age_start < 0 | d$age_start > d$age, na.rm = TRUE),
  setup_differs_from_record = sum(as.Date(d$setup_time) != as.Date(d$record_time), na.rm = TRUE),
  followup_matches_setup_time = sum(abs(d$follow_up_years - d$follow_up_setup_years) < 1e-10),
  followup_matches_record_time = sum(abs(as.numeric(as.Date(d$fup_end) - as.Date(d$record_time))/365.25 - d$follow_up_years) < 1e-7),
  packyears_differs_from_cpd_duration = sum(abs(d$packyear_num[ever(d)] - d$cpd[ever(d)] * d$year_smoked[ever(d)] / 20) > 0.1, na.rm = TRUE)))
payload <- list(title = "Table 1. Baseline characteristics and follow-up outcomes of the study population",
                columns = names(groups), sample_sizes = unname(n), rows = rows, footnotes = footnotes)
jsonlite::write_json(payload, file.path(out, "table1_layout.json"), pretty = TRUE, auto_unbox = TRUE, digits = 15, na = "null")
definitions <- list(packyears = "cpd * year_smoked / 20; summarized among ever-smokers",
                    followup = "(as.Date(fup_end) - as.Date(setup_time)) / 365.25; no 5-year truncation",
                    outcome = "event; full follow-up incident lung cancer",
                    administrative_end = "2025-12-31",
                    source_5y_fields = "Retained only for input-snapshot validation; not used in Table 1")
jsonlite::write_json(list(definitions = definitions, sources = manifest, crosschecks = do.call(rbind, crosschecks), cohorts = audit, statistics = detail), file.path(out, "table1_audit.json"), pretty = TRUE, auto_unbox = TRUE, digits = 15, na = "null")
write.csv(manifest, file.path(out, "source_manifest.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, "R_sessionInfo.txt"))
print(table, row.names = FALSE)
cat("\nAUDIT\n"); print(audit)
