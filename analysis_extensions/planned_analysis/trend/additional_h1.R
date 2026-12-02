# Compare mtDNA frequencies in the additional published individuals using site counts.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=4L || args[1]!="--data" || args[3]!="--out")
  stop("Usage: Rscript additional_h1.R --data additional_site_counts.csv --out OUTPUT")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
lineage_rule_dir <- file.path(dirname(normalizePath(script)), "..", "..", "..", "analysis")
source(file.path(lineage_rule_dir, "lineage_rules.R"))
path <- args[2]
output <- args[4]
if(!dir.exists(output)) dir.create(output,recursive=TRUE)
d <- read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(all(c("publication","country","bin_number","site_block","mt_class",
                "possible_duplicate","count") %in% names(d)))
d <- d[d$country %in% rule_set("north") &
       d$mt_class %in% c("MT8","other"),]
d$hit <- d$count*(d$mt_class=="MT8")
d$site <- paste(d$country,d$site_block,sep="|")
sources <- list()
contrasts <- list()
for (keep_duplicates in c(TRUE,FALSE)) {
  cohort <- if (keep_duplicates) d else d[d$possible_duplicate == 0, ]
  for (period in sort(unique(cohort$bin_number))) {
    period_rows <- cohort[cohort$bin_number == period, ]
    for (publication in unique(period_rows$publication)) {
      study <- period_rows[period_rows$publication == publication, ]
      sources[[length(sources) + 1L]] <- data.frame(
        keep_duplicates, period=paste0("B", period), publication=publication,
        sites=length(unique(study$site)), mt8=sum(study$hit), classifiable=sum(study$count)
      )
    }
  }
  for (later_periods in list(4L, 6:8)) {
    comparison <- cohort[cohort$bin_number %in% c(3L, later_periods), ]
    baseline <- comparison$bin_number == 3L
    counts <- rowsum(cbind(k1=comparison$hit * baseline, n1=comparison$count * baseline,
                           k2=comparison$hit * !baseline, n2=comparison$count * !baseline),
                     comparison$site, reorder=TRUE)
    totals <- colSums(counts)
    sites1 <- sum(counts[, "n1"] > 0)
    sites2 <- sum(counts[, "n2"] > 0)
    baseline_freq <- totals["k1"] / totals["n1"]
    later_freq <- if (totals["n2"] > 0) totals["k2"] / totals["n2"] else NA_real_
    record <- data.frame(
      keep_duplicates, comparison=if (length(later_periods) == 1L) "B4_minus_B3" else "B6-8_minus_B3",
      k1=unname(totals["k1"]), n1=unname(totals["n1"]), sites1,
      k2=unname(totals["k2"]), n2=unname(totals["n2"]), sites2,
      difference_pp=100 * unname(later_freq - baseline_freq), low_pp=NA_real_, high_pp=NA_real_,
      finite_draws=NA_integer_, reason=""
    )
    if (min(sites1, sites2) >= 3L) {
      # One weight per site, shared by its records in both periods.
      n_sites <- nrow(counts)
      set.seed(20261202)
      weights <- site_bootstrap_weights(n_sites, 9999L)
      draws <- crossprod(counts, weights)
      has_both_periods <- draws["n1", ] > 0 & draws["n2", ] > 0
      if (any(has_both_periods)) {
        baseline_draws <- draws["k1", has_both_periods] / draws["n1", has_both_periods]
        later_draws <- draws["k2", has_both_periods] / draws["n2", has_both_periods]
        ci <- percentile_interval(100 * (later_draws - baseline_draws))
        record$low_pp <- ci[1]
        record$high_pp <- ci[2]
      }
      record$finite_draws <- sum(has_both_periods)
    } else {
      record$reason <- "fewer than three informative sites in a comparison period"
    }
    contrasts[[length(contrasts) + 1L]] <- record
  }
}
write.csv(do.call(rbind,sources),file.path(output,"additional_source_support.csv"),row.names=FALSE,na="")
write.csv(do.call(rbind,contrasts),file.path(output,"additional_cluster_contrasts.csv"),row.names=FALSE,na="")
