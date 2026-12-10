# Refit H1 after restricting primary AADR records to Pass or PROVISIONAL_PASS.
# Use the corrected catalogue prepared by the planned-analysis runner.
# Rscript qc_trend.R --repo PATH --out DIRECTORY
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L || args[1] != "--repo" || args[3] != "--out")
  stop("Usage: Rscript qc_trend.R --repo PATH --out DIRECTORY")
source(file.path(args[2], "analysis_extensions/planned_analysis/trend/trend.R"))

lineages <- read.csv(file.path(repo, "analysis_extensions/source_lineages/results/source_lineages.csv"),
                     stringsAsFactors=FALSE)
if (!"coordinate_status" %in% names(lineages))
  stop("Use the corrected lineage table prepared by reproduce.py.")
north <- get_data()
index <- match(north$project_record_id, lineages$project_record_id)
stopifnot(!anyNA(index), !anyNA(north$strict_qc),
          all(is_true(north$strict_qc) == is_true(lineages$strict_qc[index])))
north$mt8 <- north$mt_set
groups <- list(AADR=north, strict_qc=north[is_true(north$strict_qc), , drop=FALSE])
fits <- lapply(names(groups), function(name) {
  do.call(rbind, linear_estimates(groups[[name]], "mt8", name, -900))
})
tab(fits, "qc_trend.csv")
