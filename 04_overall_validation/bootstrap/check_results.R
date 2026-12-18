args <- commandArgs(trailingOnly=TRUE)
folder <- if(length(args)) args[1] else "evaluation/main_analysis_R0p125"
rds <- file.path(folder,"main_analysis_R0p125_results.rds")
x <- readRDS(rds)
stopifnot(identical(dim(x$bootstrap),c(7L,5L,1000L)),length(unique(x$seeds))==1000L,
          x$data_summary$N==388858L,x$data_summary$Events_5y==1398L,
          identical(x$metadata$analysis_md5,tools::md5sum(names(x$metadata$analysis_md5))),
          identical(x$metadata$input_md5,tools::md5sum(names(x$metadata$input_md5))))
rows <- x$results
for (i in seq_len(nrow(rows))) {
  r <- rows[i,]
  b <- x$bootstrap[r$Field,r$Metric,]
  v <- as.numeric(c(quantile(b,c(.025,.975)),sd(b)))
  stopifnot(identical(r$Estimate,unname(x$point[r$Field,r$Metric])),
            identical(unname(unlist(r[c("Lower_95","Upper_95","Bootstrap_SE")])),v))
}
numeric_p <- function(x) as.numeric(as.character(x))
eq <- function(a,b) all(abs(a-b)<=1e-12*abs(a))
overall <- openxlsx::read.xlsx(file.path(folder,"main_analysis_R0p125_tables.xlsx"),sheet="Overall",check.names=FALSE)
for (m in c("AUC_5y","C_index_5y")) {
  comp <- subset(x$comparisons, Metric==m)
  b <- x$bootstrap[,m,]
  dif <- t(b[1,] - t(b[-1,]))
  ci <- t(apply(dif,1,quantile,c(.025,.975),names=FALSE))
  se <- apply(dif,1,sd)
  diff_point <- x$point[1,m]-x$point[-1,m]
  raw <- 2*pnorm(-abs(diff_point/se))
  adjusted <- p.adjust(raw,"holm")
  stopifnot(identical(unname(diff_point),comp$Difference),
            identical(unname(se),comp$Bootstrap_SE),identical(unname(ci[,1]),comp$Lower_95),
            identical(unname(ci[,2]),comp$Upper_95),identical(unname(raw),comp$P_Wald),
            identical(unname(adjusted),comp$P_Holm))
  col <- if (m=="AUC_5y") 5L else 7L
  stopifnot(overall[[col]][1]=="Reference",eq(numeric_p(overall[[col]][-1]),adjusted))
}
paired <- openxlsx::read.xlsx(file.path(folder,"main_analysis_R0p125_tables.xlsx"),sheet="Paired discrimination")
stopifnot(eq(paired$P_Holm,x$comparisons$P_Holm),eq(paired$P_Wald,x$comparisons$P_Wald))
print(x$metadata$extension_verification$max_absolute_difference_recomputed_prefix)
cat("Confirmed",nrow(rows),"metric summaries and 12 paired tests with B = 1000; both workbook sheets match.\n")
