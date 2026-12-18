library(dplyr)
library(Matrix)
install.packages("pkgbuild")
pkgbuild::has_build_tools(debug = TRUE)
install.packages("D:/STUDY/LEACH_LC/validation/code/xgboost_1.7.8.1.tar.gz", repos = NULL, type = "source", verbose = TRUE)
library(xgboost)

setwd("D:/STUDY/LEACH_LC/validation/code/basemodel")

# Model: PLCOall2014
# Reference：Tammemägi MC, Church TR, Hocking WG, et al. Evaluation of the lung cancer risks at which to screen ever- and never-smokers: screening rules applied to the PLCO and NLST cohorts [published correction appears in PLoS Med. 2015 Jan 28;12(1):e1001787. doi: 10.1371/journal.pmed.1001787]. PLoS Med. 2014;11(12):e1001764. Published 2014 Dec 2. doi:10.1371/journal.pmed.1001764
# Published years: 2014
# Country: US
# Targeted population: General population
# Prediction time range: 6 years
risk.plcoall2014 <- function(data) {
  plcoall2014.never.formula <- function(outcome) {
    # age = continuous
    # race = categorical
    # edu6 = ordinal
    # bmi = continuous
    # fam.lung.cancer = binary
    # prior.cancer = binary
    # copd = binary
    
    # Formula for never smokers
    formula.string <- "I(age-62)+
                    black+hispanic+asian+indian+islander+
                    I(edu6-4)+
                    I(bmi-27)+
                    fam.lung.cancer+
                    prior.cancer+
                    copd"
    
    formula(paste(outcome, "~", formula.string, collapse = ""))
  }
  
  # Formula for former smokers
  plcoall2014.former.formula <- function(outcome) {
    # age = continuous
    # race = categorical
    # edu6 = ordinal
    # bmi = continuous
    # fam.lung.cancer = binary
    # prior.cancer = binary
    # copd = binary
    # former = binary
    # cpd = cigarettes per day
    # qtyears = years quit
    # smkyears = years smoked
    formula.string <- "I(age-62)+
                    black+hispanic+asian+indian+islander+
                    I(edu6-4)+
                    I(bmi-27)+
                    fam.lung.cancer+
                    prior.cancer+
                    copd+
                    former+
                    I(100/cpd-4.021541613)+
                    I(qtyears-8.593417626)+
                    I(smkyears-27)"
    
    formula(paste(outcome, "~", formula.string, collapse = ""))
  }
  
  # Formula for current smokers
  plcoall2014.current.formula <- function(outcome) {
    # age = continuous
    # race = categorical
    # edu6 = ordinal
    # bmi = continuous
    # fam.lung.cancer = binary
    # prior.cancer = binary
    # copd = binary
    # current = binary
    # cpd = cigarettes per day
    # smkyears = years smoked
    formula.string <- "I(age-62)+
                    black+hispanic+asian+indian+islander+
                    I(edu6-4)+
                    I(bmi-27)+
                    fam.lung.cancer+
                    prior.cancer+
                    copd+
                    current+
                    I(100/cpd-4.021541613)+
                    I(smkyears-27)"
    
    formula(paste(outcome, "~", formula.string, collapse = ""))
  }
  
  # Coefficients for never smokers
  plcoall2014.never.coef <- c(
    intercept = -7.02198,
    age = 0.079597,
    black = 0.3211605,
    hispanic = -0.8203332,
    asian = -0.5241286,
    indian = 0.952699,
    islander = -1.364379,
    edu6 = -0.0879289,
    bmi = -0.028948,
    fam.lung.cancer = 0.5856777,
    prior.cancer = 0.4845208,
    copd = 0.3457265
  )
  
  # Coefficients for former smokers
  plcoall2014.former.coef <- c(
    intercept = -7.02198,
    age = 0.079597,
    black = 0.3211605,
    hispanic = -0.8203332,
    asian = -0.5241286,
    indian = 0.952699,
    islander = -1.364379,
    edu6 = -0.0879289,
    bmi = -0.028948,
    fam.lung.cancer = 0.5856777,
    prior.cancer = 0.4845208,
    copd = 0.3457265,
    former = 2.542472,
    cpd = -0.1815486,
    qtyears = -0.0321362,
    smkyears = 0.0305566
  )
  
  # Coefficients for current smokers
  plcoall2014.current.coef <- c(
    intercept = -7.02198,
    age = 0.079597,
    black = 0.3211605,
    hispanic = -0.8203332,
    asian = -0.5241286,
    indian = 0.952699,
    islander = -1.364379,
    edu6 = -0.0879289,
    bmi = -0.028948,
    fam.lung.cancer = 0.5856777,
    prior.cancer = 0.4845208,
    copd = 0.3457265,
    current = 2.799727,
    cpd = -0.1815486,
    smkyears = 0.0305566
  )
  
  # Create binary variables for race and smoking history based on input data
  data$black <- 1 * (data$race == 1)
  data$hispanic <- 1 * (data$race == 2)
  data$fam.lung.cancer <- 1 * (data$fam.lung.trend > 0)
  data$former <- 1 * (data$smkstatus == 1)
  data$current <- 1 * (data$smkstatus == 2)
  data$edu6 <- ifelse(data$edu == 0, 1, data$edu)
  vars <- c(
    "age",
    "black", "hispanic", "asian", "islander", "indian",
    "edu6",
    "bmi",
    "fam.lung.cancer",
    "prior.cancer",
    "copd",
    "cpd",
    "former",
    "current",
    "smkyears",
    "qtyears"
  )
  
  var.not.in <- names(data)[!(names(data) %in% vars) & sapply(data, function(x) sum(is.na(x))) == 0][1] # SELECT ARBITRARY VAR FOR OUTCOME
  
  # Linear predictor for never smokers, calculated only for complete cases
  lp.never <- ifelse(complete.cases(subset(data, select = c(
    "age", "black", "hispanic", "asian", "islander", "indian", "edu6", "bmi", "fam.lung.cancer",
    "prior.cancer", "copd"
  ))), model.matrix(plcoall2014.never.formula(var.not.in), data) %*% plcoall2014.never.coef, NA)
  # Linear predictor for former smokers, calculated only for complete cases
  lp.former <- ifelse(complete.cases(subset(data, select = c(
    "age", "black", "hispanic", "asian", "islander", "indian", "edu6", "bmi", "fam.lung.cancer",
    "prior.cancer", "copd", "cpd", "former", "smkyears", "qtyears"
  ))), model.matrix(plcoall2014.former.formula(var.not.in), data) %*% plcoall2014.former.coef, NA)
  # Linear predictor for current smokers, calculated only for complete cases
  lp.current <- ifelse(complete.cases(subset(data, select = c(
    "age", "black", "hispanic", "asian", "islander", "indian", "edu6", "bmi", "fam.lung.cancer",
    "prior.cancer", "copd", "cpd", "current", "smkyears"
  ))), model.matrix(plcoall2014.current.formula(var.not.in), data) %*% plcoall2014.current.coef, NA)
  
  # Combine the linear predictors based on smoking status: never (0), former (1), or current (2)
  lp <- ifelse(data$smkstatus == 0, lp.never, ifelse(data$smkstatus == 1, lp.former, ifelse(data$smkstatus == 2, lp.current, NA)))
  
  # Calculate the probability of lung cancer risk based on the linear predictor
  r.plcoall2014 <- data.frame(exp(lp) / (1 + exp(lp)))
  colnames(r.plcoall2014) <- "plcoall2014.6y"
  r.plcoall2014
}




# Model: LLPi
# Reference：Marcus MW, Chen Y, Raji OY, Duffy SW, Field JK. LLPi: Liverpool Lung Project Risk Prediction Model for Lung Cancer Incidence. Cancer Prev Res (Phila). 2015;8(6):570-575. doi:10.1158/1940-6207.CAPR-14-0438
# Published years: 2015
# Country: UK
# Targeted population: General population
# Prediction time range: 8.7 years
risk.llpi <- function(data) {
  data$male <- as.numeric(data$female == 0)
  # family history of lung cancer treated as late onset
  lp <- 0.036 * data$age + 0.391 * data$male + 0.043 * data$smkyears + 0.890 * data$copd + 1.044 * data$prior.cancer + 0.521 * I(data$fam.cancer.onset == 1) + 0.071 * I(data$fam.cancer.onset == 2)
  
  # 0.9728386 is the baseline survival at 8.7 years in the liverpool data
  # 3.556 is the mean linear predictor in the liverpool data
  r.llpi <- data.frame(1 - 0.9728386**(exp(lp - 3.556)))
  colnames(r.llpi) <- "llpi.8.7y"
  r.llpi
}

# Model: LLPv3
# Reference：Field JK, Vulkan D, Davies MPA, Duffy SW, Gabe R. Liverpool Lung Project lung cancer risk stratification model: calibration and prospective validation. Thorax. 2021;76(2):161-168. doi:10.1136/thoraxjnl-2020-215158
# Published years: 2021
# Country: UK
# Targeted population: General population
# Prediction time range: 5 years
risk.llpv3 <- function(data) {
  # To make the probabilities interpretable, they used Liverpool data to estimate the beta0, intercept here is from model
  llpv3.intercepts <- data.frame(
    intercept = -c(
      9.84, 8.94, 8.09, 7.41, 6.75, 6.34, 6.09, 5.61, 5.46,
      10.37, 8.53, 7.93, 6.97, 6.69, 6.46, 5.96, 5.70, 5.89
    ),
    age = rep(1:9, 2),
    female = rep(c(0, 1), each = 9)
  )
  
  llpv3.intercept <- function(age, female) {
    # Assign age groups
    age.group <- function(age) {
      if (age < 45) {
        1
      } else if (age < 50) {
        2
      } else if (age < 55) {
        3
      } else if (age < 60) {
        4
      } else if (age < 65) {
        5
      } else if (age < 70) {
        6
      } else if (age < 75) {
        7
      } else if (age < 80) {
        8
      } else {
        9
      }
    }
    
    value <- function(age, age.cat, female) {
      if (age.cat == 1) {
        llpv3.intercepts$intercept[llpv3.intercepts$female == female &
                                     llpv3.intercepts$age == age.cat]
      } else if (age.cat == 2) {
        sum(c(50 - age - 0.5, 0.5 + age - 45) * llpv3.intercepts$intercept[llpv3.intercepts$female == female &
                                                                             llpv3.intercepts$age >= 2 & llpv3.intercepts$age <= 3]) / 5
      } else if (age.cat == 3) {
        sum(c(55 - age - 0.5, 0.5 + age - 50) * llpv3.intercepts$intercept[llpv3.intercepts$female == female &
                                                                             llpv3.intercepts$age >= 3 & llpv3.intercepts$age <= 4]) / 5
      } else if (age.cat == 4) {
        sum(c(60 - age - 0.5, 0.5 + age - 55) * llpv3.intercepts$intercept[llpv3.intercepts$female == female &
                                                                             llpv3.intercepts$age >= 4 & llpv3.intercepts$age <= 5]) / 5
      } else if (age.cat == 5) {
        sum(c(65 - age - 0.5, 0.5 + age - 60) * llpv3.intercepts$intercept[llpv3.intercepts$female == female &
                                                                             llpv3.intercepts$age >= 5 & llpv3.intercepts$age <= 6]) / 5
      } else if (age.cat == 6) {
        sum(c(70 - age - 0.5, 0.5 + age - 65) * llpv3.intercepts$intercept[llpv3.intercepts$female == female &
                                                                             llpv3.intercepts$age >= 6 & llpv3.intercepts$age <= 7]) / 5
      } else if (age.cat == 7) {
        sum(c(75 - age - 0.5, 0.5 + age - 70) * llpv3.intercepts$intercept[llpv3.intercepts$female == female &
                                                                             llpv3.intercepts$age >= 7 & llpv3.intercepts$age <= 8]) / 5
      } else if (age.cat == 8) {
        sum(c(80 - age - 0.5, 0.5 + age - 75) * llpv3.intercepts$intercept[llpv3.intercepts$female == female &
                                                                             llpv3.intercepts$age >= 8 & llpv3.intercepts$age <= 9]) / 5
      } else {
        llpv3.intercepts$intercept[llpv3.intercepts$female == female &
                                     llpv3.intercepts$age == age.cat]
      }
    }
    
    value(age, age.group(age), female)
  }
  
  
  data$smkyears.cat <- cut(data$smkyears, c(-1, 1, 20, 40, 60, max(data$smkyears, na.rm = TRUE) + 61), right = FALSE, lab = 1:5)
  # Manually construct the intercept
  intercept <- mapply(llpv3.intercept, age = data$age, female = data$female)
  
  x <- intercept +
    0.6025 * data$pneu +
    0.6343 * data$prior.cancer +
    0.6754 * data$asb +
    0.7034 * I(data$fam.cancer.onset == 1) +
    0.1677 * I(data$fam.cancer.onset == 2) +
    0.7692 * I(data$smkyears.cat == 2) +
    1.4516 * I(data$smkyears.cat == 3) +
    2.5072 * I(data$smkyears.cat == 4) +
    2.7243 * I(data$smkyears.cat == 5)
  
  r.llpv3 <- ifelse(complete.cases(subset(data, select = c(
    "asb",
    "smkyears",
    "pneu",
    "prior.cancer",
    "fam.cancer.onset"
  ))), exp(x) / (1 + exp(x)), NA)
  r.llpv3 <- data.frame(r.llpv3)
  colnames(r.llpv3) <- "llpv3.5y"
  r.llpv3
}

# Model: OWL
# Reference：Pan Z, Zhang R, Shen S, et al. OWL: an optimized and independently validated machine learning prediction model for lung cancer screening based on the UK Biobank, PLCO, and NLST populations. EBioMedicine. 2023;88:104443. doi:10.1016/j.ebiom.2023.104443
# Published years: 2023
# Country: UK
# Targeted population: General population
# Prediction time range: 1-8 years
risk.owl <- function(data, nyears) {
  owl.data <- data[, 1:15]
  colnames(owl.data) <- extra_data$vindependents
  owl.data$age <- data$age
  owl.data$gender <- ifelse(data$female == 0, 1, 0)
  owl.data$edu_level <- ifelse(data$edu == 0, 1, data$edu)
  owl.data$bmi <- data$bmi
  owl.data$smoke_status <- data$smkstatus
  owl.data$age_begin_smoke <- ifelse(owl.data$smoke_status == 0, 99, data$smoke.age.start)
  owl.data$smoke_last_yr <- ifelse(owl.data$smoke_status == 0, 0, as.numeric(data$smkyears) + 1)
  owl.data$smoke_quit_year <- ifelse(owl.data$smoke_status == 1, data$qtyears, 0)
  owl.data$ncig <- ifelse(owl.data$smoke_status == 0, 0, data$cpd)
  owl.data$packyr <- ifelse(owl.data$smoke_status == 0, 0, owl.data$ncig * owl.data$smoke_last_yr / 20)
  owl.data$diabetes <- data$diabetes
  owl.data$copd <- data$copd
  owl.data$emphysema <- data$emp
  owl.data$bronchitis <- data$bron
  owl.data$FDRLC <- data$fam.smoke.cancer
  
  vindependets <- extra_data$vindependents
  beta <- extra_data$beta
  baseline_hazard <- extra_data$baseline_hazard
  
  xgb.owl <- list(data = Matrix(data.matrix(owl.data[, vindependets]),
                                sparse = TRUE
  ))
  
  risk <- predict(owl,
                  newdata = xgb.DMatrix(data = xgb.owl$data)
  )
  
  # Calculate the OWL risk score
  riskscore <- beta * log(risk)
  
  # Calculate the OWL absolute risk within 8-years follow-up.
  surv_prob <- exp(exp(riskscore) %*% -matrix(baseline_hazard[, 1], nrow = 1))
  r.owl <- data.frame(1 - surv_prob[, findInterval(nyears, baseline_hazard[, 2])])
  
  colnames(r.owl) <- paste0("owl.", nyears, "y")
  
  r.owl
}

# Model: LCRS
# Reference：Ma Z, Lv J, Zhu M, et al. Lung cancer risk score for ever and never smokers in China. Cancer Commun (Lond). 2023;43(8):877-895. doi:10.1002/cac2.12463
# Published years: 2023
# Country: China
# Targeted population: General population
# Prediction time range: 3/5/6/10 years
risk.lcrs <- function(data, nyears) {
  # Calculate LCRS for ever smokers (current or former smokers)
  lcrs.ever <- ifelse(data$smkstatus == 1 | data$smkstatus == 2,
                      0.559 * I(data$age >= 40 & data$age < 45) +
                        1.023 * I(data$age >= 45 & data$age < 50) +
                        1.565 * I(data$age >= 50 & data$age < 55) +
                        1.906 * I(data$age >= 55 & data$age < 60) +
                        2.182 * I(data$age >= 60 & data$age < 65) +
                        2.525 * I(data$age >= 65 & data$age < 70) +
                        2.659 * I(data$age >= 70) +
                        0.417 * data$urban +
                        0.393 * I(data$edu >= 2 & data$edu < 5) +
                        0.455 * I(data$edu <= 1) +
                        0.022 * I(data$height >= 160 & data$height < 165) +
                        0.128 * I(data$height >= 165 & data$height < 170) +
                        0.135 * I(data$height >= 170) +
                        0.201 * I(data$bmi >= 18.5 & data$bmi < 24) +
                        0.552 * I(data$bmi < 18.5) +
                        0.282 * data$frequent.cough +
                        0.332 * data$copd +
                        0.589 * data$prior.cancer +
                        0.300 * I(data$fam.lung.trend >= 2) +
                        0.122 * I(data$cpd >= 10 & data$cpd < 15) +
                        0.232 * I(data$cpd >= 15 & data$cpd < 20) +
                        0.402 * I(data$cpd >= 20 & data$cpd < 25) +
                        0.546 * I(data$cpd >= 25 & data$cpd < 30) +
                        0.582 * I(data$cpd >= 30 & data$cpd < 35) +
                        0.636 * I(data$cpd >= 35) +
                        0.345 * I(data$smkyears >= 10 & data$smkyears < 20) +
                        0.495 * I(data$smkyears >= 20 & data$smkyears < 30) +
                        0.773 * I(data$smkyears >= 30 & data$smkyears < 40) +
                        1.046 * I(data$smkyears >= 40 & data$smkyears < 50) +
                        1.199 * I(data$smkyears >= 50) +
                        0.220 * data$smk.into.lung +
                        0.188 * I(data$qtyears <= 5), NA
  )
  
  # Calculate LCRS for never smokers
  lcrs.never <- ifelse(data$smkstatus == 0,
                       0.802 * I(data$age >= 40 & data$age < 45) +
                         1.184 * I(data$age >= 45 & data$age < 50) +
                         1.596 * I(data$age >= 50 & data$age < 55) +
                         1.890 * I(data$age >= 55 & data$age < 60) +
                         2.364 * I(data$age >= 60 & data$age < 65) +
                         2.570 * I(data$age >= 65 & data$age < 70) +
                         2.615 * I(data$age >= 70) +
                         0.174 * data$urban +
                         0.128 * I(data$height >= 150 & data$height < 155) +
                         0.142 * I(data$height >= 155 & data$height < 160) +
                         0.229 * I(data$height >= 160) +
                         0.159 * I(data$bmi >= 18.5 & data$bmi < 24) +
                         0.371 * I(data$bmi < 18.5) +
                         0.122 * I(data$low.activity) +
                         0.186 * data$frequent.cough +
                         0.395 * data$copd +
                         0.792 * data$prior.cancer +
                         0.277 * I(data$fam.lung.trend >= 2), NA
  )
  
  # Combine lcrs for ever smokers and never smokers based on smoking status
  lcrs <- ifelse(data$smkstatus == 0, lcrs.never,
                 ifelse(data$smkstatus == 1 | data$smkstatus == 2, lcrs.ever, NA)
  )
  
  # Calculate the hazard ratio for lung cancer risk based on lcrs
  hr.lcrs <- ifelse(data$smkstatus == 0, exp(lcrs - 1.795),
                    ifelse(data$smkstatus == 1 | data$smkstatus == 2, exp(lcrs - 3.460), NA)
  )
  
  # Calculate n-year risk in the same order requested by nyears.
  r.lcrs <- lapply(nyears, function(year) {
    if (year == 3) {
      ifelse(data$smkstatus == 0, 1 - 0.998941**hr.lcrs,
             ifelse(data$smkstatus == 1 | data$smkstatus == 2, 1 - 0.997501**hr.lcrs, NA))
    } else if (year == 5) {
      ifelse(data$smkstatus == 0, 1 - 0.998060**hr.lcrs,
             ifelse(data$smkstatus == 1 | data$smkstatus == 2, 1 - 0.995305**hr.lcrs, NA))
    } else if (year == 6) {
      ifelse(data$smkstatus == 0, 1 - 0.997527**hr.lcrs,
             ifelse(data$smkstatus == 1 | data$smkstatus == 2, 1 - 0.993970**hr.lcrs, NA))
    } else if (year == 10) {
      ifelse(data$smkstatus == 0, 1 - 0.994893**hr.lcrs,
             ifelse(data$smkstatus == 1 | data$smkstatus == 2, 1 - 0.987736**hr.lcrs, NA))
    }
  })
  r.lcrs <- data.frame(r.lcrs)
  colnames(r.lcrs) <- paste0("lcrs.", nyears, "y")
  r.lcrs
}
# function to check the input data frame or matrix
checkInputData <- function(x, minNC = 35) {
  if (!length(x)) stop("ERROR: input data has length 0")
  if (!is.data.frame(x) && !is.matrix(x)) stop("ERROR: input data must be a matrix or data frame")
  nc <- ncol(x)
  if (nc < minNC) stop(paste0("ERROR: input data must have at least ", minNC, " columns"))
  if (is.matrix(x) && !is.numeric(x)) stop("ERROR: input data must be a numeric matrix or data frame with numeric columns")
  
  if (is.data.frame(x)) {
    err <- 0
    for (i in 1:minNC) {
      vec <- x[, i, drop = TRUE]
      tmp <- is.character(vec) || (!is.numeric(vec) && !all(!is.finite(vec)))
      if (tmp) {
        msg <- paste0("ERROR: column ", i, " of the input data is not numeric\n")
        cat(msg)
        err <- 1
      }
    }
    if (err) stop("ERROR: input data must be a numeric matrix or data frame with numeric columns")
  }
  
  # Convert non-finite values (NA, NaN, Inf, etc) to NA
  for (i in 1:minNC) {
    tmp <- !is.finite(x[, i, drop = TRUE])
    if (any(tmp)) x[tmp, i] <- NA
  }
  
  # Check for missing age and gender
  tmp <- !is.finite(x[, 1, drop = TRUE]) | !is.finite(x[, 2, drop = TRUE])
  if (any(tmp)) {
    stop("ERROR: missing values are not allowed for columns 1 and 2 (age and gender)")
  }
  
  err <- checkAllCols(x, minNC = minNC)
  if (err) stop("ERROR with input data, see ERROR message(s) above")
  
  # Only return cols that are needed
  x <- as.matrix(x[, 1:minNC, drop = FALSE])
  
  x
}

# Function to check the columns of the input data frame or matrix
checkAllCols <- function(x, minNC = 35) {
  err <- 0
  
  err <- err + checkNumCol(x[, 1, drop = TRUE], 1, minVal = 1)
  err <- err + checkCatCol(x[, 2, drop = TRUE], 2, 0:1, c("Male", "Female"))
  err <- err + checkCatCol(x[, 3, drop = TRUE], 3, 0:2, c("Never smokers", "Former smokers", "Current smokers"))
  err <- err + checkNumCol(x[, 4, drop = TRUE], 4, minVal = 0)
  err <- err + checkNumCol(x[, 5, drop = TRUE], 5, minVal = 0)
  err <- err + checkNumCol(x[, 6, drop = TRUE], 6, minVal = 0)
  err <- err + checkCatCol(x[, 7, drop = TRUE], 7, 0:3, c(
    "Non-hispanic white",
    "Non-hispanic Black/African American",
    "Hispanic", "Other Ethnicity"
  ))
  err <- err + checkCatCol(x[, 8, drop = TRUE], 8, 0:1, c("No Emphysema", "Emphysema"))
  err <- err + checkCatCol(x[, 9, drop = TRUE], 9, 0:2, NULL)
  err <- err + checkNumCol(x[, 10, drop = TRUE], 10, minVal = 0)
  err <- err + checkCatCol(x[, 11, drop = TRUE], 11, 0:6, c(
    "Primary and below",
    "junior high school graduate",
    "high school graduate",
    "post high school, no college",
    "associate degree/some college",
    "bachelors degree", "graduate school"
  ))
  for (i in 12:14) err <- err + checkCatCol(x[, i, drop = TRUE], i, 0:1, c("No", "Yes"))
  err <- err + checkCatCol(x[, 15, drop = TRUE], 15, 0:2, c("none", "early onset", "late onset"))
  err <- err + checkCatCol(x[, 16, drop = TRUE], 16, 0:1, c("No", "Yes"))
  err <- err + checkCatCol(x[, 17, drop = TRUE], 17, 0:1, c("No", "Yes"))
  err <- err + checkCatCol(x[, 18, drop = TRUE], 18, 0:1, c(
    "not having two or more first degree relatives with cancer",
    "having two or more first degree relatives with cancer"
  ))
  err <- err + checkCatCol(x[, 19, drop = TRUE], 19, 0:1, c(
    "not having one or more first degree relatives with smoking cancer",
    "having one or more first degree relatives with smoking cancer"
  ))
  err <- err + checkCatCol(x[, 20, drop = TRUE], 20, 0:1, c("hay fever", "No hay fever"))
  err <- err + checkCatCol(x[, 21, drop = TRUE], 21, 0:1, c("Not Asian", "Asian"))
  err <- err + checkCatCol(x[, 22, drop = TRUE], 22, 0:1, c("Not Islaner", "Islander"))
  err <- err + checkCatCol(x[, 23, drop = TRUE], 23, 0:1, c("Not Indian", "Indian"))
  err <- err + checkCatCol(x[, 24, drop = TRUE], 24, 0:1, c("Environment tobacco smoke", "No environment tobacco smoke"))
  err <- err + checkNumCol(x[, 25, drop = TRUE], 25, minVal = 0)
  err <- err + checkCatCol(x[, 26, drop = TRUE], 26, 0:1, c("No bronchitis", "bronchitis"))
  err <- err + checkCatCol(x[, 27, drop = TRUE], 27, 0:3, c(
    "No activity", "Light activity",
    "Moderate activity", "Heavy activity"
  ))
  err <- err + checkCatCol(x[, 28, drop = TRUE], 28, 0:1, c("High level activity", "Low level activity"))
  err <- err + checkCatCol(x[, 29, drop = TRUE], 29, 0:1, c("No", "Yes"))
  err <- err + checkNumCol(x[, 30, drop = TRUE], 30, minVal = 0)
  err <- err + checkCatCol(x[, 31, drop = TRUE], 31, 0:1, c("Not cough daily", "Cough daily"))
  err <- err + checkNumCol(x[, 32, drop = TRUE], 32, minVal = 0)
  err <- err + checkCatCol(x[, 33, drop = TRUE], 33, 0:1, c("Rural", "Urban"))
  err <- err + checkCatCol(x[, 34, drop = TRUE], 34, 0:1, c("Not frequent cough", "Frequent cough"))
  err <- err + checkCatCol(x[, 35, drop = TRUE], 35, 0:1, c("Not smoke into lungs", "Smoke into lungs"))
  
  err
}

# Function to check for valid levels of a categorical vector
checkCatCol <- function(vec, col, levels, values) {
  err <- 0
  tmp <- (is.finite(vec) & !(vec %in% levels))
  if (any(tmp)) {
    if (length(values)) {
      str <- paste(levels, values, sep = "=")
      str <- paste(str, collapse = ", ", sep = "")
    } else {
      str <- paste(levels, collapse = ", ", sep = "")
    }
    msg <- paste0("ERROR: column ", col, " must be coded as ", str, "\n")
    cat(msg)
    err <- 1
  }
  err
}

# Function to check for valid levels of a categorical vector
checkNumCol <- function(vec, col, minVal = 0) {
  err <- 0
  tmp <- is.finite(vec) & (vec < minVal)
  tmp[is.na(tmp)] <- FALSE
  if (any(tmp)) {
    msg <- paste0("ERROR: column ", col, " must have values >= ", minVal, "\n")
    cat(msg)
    err <- 1
  }
  err
}

checkInt <- function(obj, name, min = NULL, max = NULL) {
  len <- length(obj)
  if (len < 1) stop(paste0("ERROR: ", name, " must only contain integers"))
  if (!is.numeric(obj)) stop(paste0("ERROR: ", name, " must only contain integers"))
  if (!is.finite(obj)) stop(paste0("ERROR: ", name, " must only contain integers"))
  if (obj != floor(obj)) stop(paste0("ERROR: ", name, " must only contain integers"))
  if (length(min) && (obj < min)) {
    msg <- paste0("ERROR: ", name, " must be >= ", min)
    stop(msg)
  }
  if (length(max) && (obj > max)) {
    msg <- paste0("ERROR: ", name, " must be <= ", max)
    stop(msg)
  }
  
  NULL
}

checklcrs <- function(obj, name, nyears = c(3, 5, 6, 10)) {
  len <- length(obj)
  if (len < 1) stop(paste0("ERROR: ", name, " must only contain integers"))
  if (!is.numeric(obj)) stop(paste0("ERROR: ", name, " must only contain integers"))
  if (!is.finite(obj)) stop(paste0("ERROR: ", name, " must only contain integers"))
  if (obj != floor(obj)) stop(paste0("ERROR: ", name, " must only contain integers"))
  if (!(obj %in% nyears)) {
    msg <- paste0("ERROR: ", name, " must only contain the following numbers: 3,5,6,10")
    stop(msg)
  }
  
  NULL
}

checkcharacter <- function(input_strings, allowed_strings) {
  invalid_strings <- c()
  
  for (i in input_strings) {
    if (!is.character(i)) {
      stop("ERROR: models must only contain character vectors")
    }
    if (!(i %in% allowed_strings)) {
      invalid_strings <- c(invalid_strings, i)
    }
  }
  if (length(invalid_strings) > 0) {
    stop(paste("ERROR: The following models are not in the allowed list:", paste(invalid_strings, collapse = ", ")))
  }
  
  NULL
}

#' Wrapper to the cut() function
#'
#' A wrapper to the cut() function, so that you can automatically break into quantiles as
#' the default behavior, otherwise if the breakpoints are included, then just break on those.
#' In all cases, include.lowest is set to True
#' @export
cuts <- function(data, npieces, simple.labels = TRUE, ...) {
  if (length(npieces) == 0 | any(is.na(npieces)) | any(!is.numeric(npieces))) {
    stop("npieces must be a numeric scalar or a vector of breakpoints")
  }
  
  if (length(npieces) == 1) {
    # Just break into quantiles.  Use quantile labelling: Q1,Q2,Q3,etc. if you want
    if (simple.labels) {
      cutdata <- cut(data,
                     breaks = quantile(data, seq(0, 1, 1 / npieces), na.rm = T, ...),
                     include.lowest = T, labels = paste("Q", 1:npieces, sep = ""), ...
      )
    } else {
      cutdata <- cut(data,
                     breaks = quantile(data, seq(0, 1, 1 / npieces), na.rm = T, ...),
                     include.lowest = T, ...
      )
    }
  } else
    # Break into pieces as specified by the breakpoints
    if (simple.labels) {
      cutdata <- cut(data,
                     breaks = npieces, include.lowest = T,
                     labels = paste("Q", 1:(length(npieces) - 1), sep = ""), ...
      )
    } else {
      cutdata <- cut(data, breaks = npieces, include.lowest = T, ...)
    }
  
  return(cutdata)
}

lcrisks <- function(data,
                    models = c("plcoall2014", "llpi", "llpv3", "owl", "lcrs"),
                    nyears = 5) {
  x <- checkInputData(data)
  allowed.models <- c("plcoall2014", "llpi", "llpv3", "owl", "lcrs")
  checkcharacter(models, allowed.models)
  if (!length(nyears)) nyears <- 5
  
  missing_columns <- which(apply(data, 2, function(x) any(is.na(x))))
  if (length(missing_columns) > 0) {
    warning("The following columns contain missing values: ", paste(missing_columns, collapse = ", "))
  }
  
  if (length(nyears) && "owl" %in% models) {
    for (i in nyears) {
      checkInt(i, "nyears.owl", min = 1, max = 8)
    }
  }
  if (length(nyears) && "lcrs" %in% models) {
    for (i in nyears) {
      checklcrs(i, "nyears.lcrs", nyears = c(3, 5, 6, 10))
    }
  }
  
  age <- ifelse(is.na(x[, 1]) == 0 & x[, 1] > 0, x[, 1], NA)
  female <- ifelse(is.na(x[, 2]) == 0 & x[, 2] %in% c(0, 1), x[, 2], NA)
  smkstatus <- ifelse(is.na(x[, 3]) == 0 & x[, 3] %in% c(0, 1, 2), x[, 3], NA)
  smkyears <- ifelse(is.na(x[, 4]) == 0 & x[, 4] >= 0, x[, 4], NA)
  smkyears[!is.na(smkstatus) & smkstatus == 0] <- 0
  qtyears <- ifelse(is.na(x[, 5]) == 0 & x[, 5] >= 0, x[, 5], NA)
  qtyears[!is.na(smkstatus) & (smkstatus == 2)] <- 0
  qtyears[!is.na(smkstatus) & (smkstatus == 0)] <- 999
  cpd <- ifelse(is.na(x[, 6]) == 0 & x[, 6] >= 0, x[, 6], NA)
  cpd[!is.na(smkstatus) & smkstatus == 0] <- 0
  race <- as.factor(ifelse(is.na(x[, 7]) == 0 & x[, 7] %in% c(0, 1, 2, 3), x[, 7], NA))
  emp <- ifelse(is.na(x[, 8]) == 0 & x[, 8] %in% c(0, 1), x[, 8], NA)
  fam.lung.trend <- ifelse(is.na(x[, 9]) == 0 & x[, 9] %in% c(0, 1, 2), x[, 9], NA)
  bmi <- ifelse(is.na(x[, 10]) == 0 & x[, 10] > 0, x[, 10], NA)
  edu <- ifelse(is.na(x[, 11]) == 0 & x[, 11] %in% c(0, 1, 2, 3, 4, 5, 6), x[, 11], NA)
  smoke.age.start <- ifelse(is.na(age - smkyears - qtyears) == 0 & age - smkyears - qtyears >= 0, age - smkyears - qtyears, NA)
  asb <- ifelse(is.na(x[, 12]) == 0 & x[, 12] %in% c(0, 1), x[, 12], NA)
  pneu <- ifelse(is.na(x[, 13]) == 0 & x[, 13] %in% c(0, 1), x[, 13], NA)
  prior.cancer <- ifelse(is.na(x[, 14]) == 0 & x[, 14] %in% c(0, 1), x[, 14], NA)
  fam.cancer.onset <- as.factor(ifelse(is.na(x[, 15]) == 0 & x[, 15] %in% c(0, 1, 2), x[, 15], NA))
  copd <- ifelse(is.na(x[, 16]) == 0 & x[, 16] %in% c(0, 1), x[, 16], NA)
  fam.smoke.cancer <- ifelse(is.na(x[, 19]) == 0 & x[, 19] %in% c(0, 1), x[, 19], NA)
  asian <- ifelse(is.na(x[, 21]) == 0 & x[, 21] %in% c(0, 1), x[, 21], NA)
  islander <- ifelse(is.na(x[, 22]) == 0 & x[, 22] %in% c(0, 1), x[, 22], NA)
  indian <- ifelse(is.na(x[, 23]) == 0 & x[, 23] %in% c(0, 1), x[, 23], NA)
  bron <- ifelse(is.na(x[, 26]) == 0 & x[, 26] %in% c(0, 1), x[, 26], NA)
  low.activity <- ifelse(is.na(x[, 28]) == 0 & x[, 28] %in% c(0, 1), x[, 28], NA)
  diabetes <- ifelse(is.na(x[, 29]) == 0 & x[, 29] %in% c(0, 1), x[, 29], NA)
  height <- ifelse(is.na(x[, 32]) == 0 & x[, 32] > 0, x[, 32], NA)
  urban <- ifelse(is.na(x[, 33]) == 0 & x[, 33] %in% c(0, 1), x[, 33], NA)
  frequent.cough <- ifelse(is.na(x[, 34]) == 0 & x[, 34] %in% c(0, 1), x[, 34], NA)
  smk.into.lung <- ifelse(is.na(x[, 35]) == 0 & x[, 35] %in% c(0, 1), x[, 35], NA)
  
  covar <- data.frame(
    age = age,
    bmi = bmi,
    cpd = cpd,
    emp = emp,
    fam.lung.trend = fam.lung.trend,
    female = female,
    qtyears = qtyears,
    smkyears = smkyears,
    race = race,
    edu = edu,
    asb = asb,
    smoke.age.start = smoke.age.start,
    pneu = pneu,
    prior.cancer = prior.cancer,
    fam.cancer.onset = fam.cancer.onset,
    copd = copd,
    fam.smoke.cancer = fam.smoke.cancer,
    asian = asian,
    islander = islander,
    indian = indian,
    smkstatus = smkstatus,
    bron = bron,
    low.activity = low.activity,
    diabetes = diabetes,
    height = height,
    urban = urban,
    frequent.cough = frequent.cough,
    smk.into.lung = smk.into.lung
  )
  
  out <- data.frame(number = 1:nrow(covar))
  
  model.list <- list(
    plcoall2014 = list(fn = risk.plcoall2014, args = list()),
    llpi = list(fn = risk.llpi, args = list()),
    llpv3 = list(fn = risk.llpv3, args = list()),
    owl = list(fn = risk.owl, args = list(nyears = nyears)),
    lcrs = list(fn = risk.lcrs, args = list(nyears = nyears))
  )
  
  for (model in models) {
    model.fn <- model.list[[model]]$fn
    model.args <- model.list[[model]]$args
    model.result <- do.call(model.fn, c(list(covar), model.args))
    out <- cbind(out, model.result)
  }
  
  out[, -1]
}

load('sysdata.rda')

data <- readRDS("D:/STUDY/LEACH_LC/validation/code/data_preparation/data7.rds")
lcrisks_rlt <- lcrisks(data,
                    models = c("plcoall2014",  "llpi",  "llpv3", "owl","lcrs"),
                    nyears = c(5))

lcrisks_rlt <- data %>% 
  select("idcard") %>% 
  cbind(lcrisks_rlt)
saveRDS(lcrisks_rlt,file='lcrisk_rlt.rds')

#加入jphc风险后形成最后的分析数据集
lcrisk <- readRDS("D:/STUDY/LEACH_LC/validation/code/basemodel/lcrisk_rlt.rds")
jphcrisk <- readRDS("D:/STUDY/LEACH_LC/validation/code/basemodel/jphcrisk.rds")
data7 <- readRDS("D:/STUDY/LEACH_LC/validation/code/data_preparation/data7_new.rds")
data8 <- readRDS("D:/STUDY/LEACH_LC/validation/code/data_preparation/data8.rds")

data7_risk <- data7 %>% 
  left_join(jphcrisk,by="idcard") %>% 
  left_join(lcrisk,by="idcard")
data8_risk <- data8 %>% 
  left_join(jphcrisk,by="idcard") %>% 
  left_join(lcrisk,by="idcard")
saveRDS(data7_risk,file="D:/STUDY/LEACH_LC/validation/code/basemodel/data7_risk_new.rds")
saveRDS(data8_risk,file="D:/STUDY/LEACH_LC/validation/code/basemodel/data8_risk.rds")
