# Sensitivity to uncertainty in the chronological predictor. Uniform draws
# are working scenarios inside the printed bounds, not calibrated posteriors.
# Run from the repository root after source reconstruction.
source("analysis_extensions/review_trajectories/review.R")
date_draws <- function(coded_path,source_path,out,n_draw=400L,seed=20261202L) {
  d <- prepare_records(read.csv(coded_path),read.csv(source_path))
  bb <- display_bounds(d$date_display)
  d <- d[complete.cases(bb),]; bb <- bb[complete.cases(bb),,drop=FALSE]
  stopifnot(nrow(bb)==nrow(d),all(bb[,1]<=bb[,2]))
  set.seed(seed)
  sites <- as.integer(droplevels(d$site))
  cohorts <- list(five_countries=seq_len(nrow(d)),
                  Kazakhstan_Kyrgyzstan=which(d$country %in% c("Kazakhstan","Kyrgyzstan")))
  tasks <- expand.grid(region=names(cohorts),marker_set=c("mt_set","y_r1ab"),
                       quantiles=c("one_per_individual","one_per_site"),stringsAsFactors=FALSE)
  # All markers and both geographical scopes use the same date draw per person.
  slopes <- matrix(NA_real_,n_draw,nrow(tasks)); est <- rep(NA_real_,nrow(tasks))
  for(j in seq_len(nrow(tasks))) {
    k <- tasks[j,]; u <- d[cohorts[[k$region]],]
    est[j] <- fit_time(u,k$marker_set,"geo_study","linear")$slope_per_1000y
  }
  for(b in seq_len(n_draw)) {
    rank_draw <- list(one_per_individual=runif(nrow(d)), one_per_site=runif(max(sites))[sites])
    for(j in seq_len(nrow(tasks))) {
      k <- tasks[j,]; ix <- cohorts[[k$region]]
      u <- d[ix,]; u$year <- bb[ix,1]+rank_draw[[k$quantiles]][ix]*(bb[ix,2]-bb[ix,1])
      slopes[b,j] <- fit_time(u,k$marker_set,"geo_study","linear")$slope_per_1000y
    }
  }
  for(j in seq_len(nrow(tasks))) {
    k <- tasks[j,]; u <- d[cohorts[[k$region]],]
    v <- slopes[,j];v <- v[is.finite(v)]
    stopifnot(length(v)>0L)
    tasks$n_classifiable[j] <- sum(!is.na(u[[k$marker_set]]))
    tasks$central_year_slope_same_records[j] <- est[j]
    tasks$working_slope_q025[j] <- unname(quantile(v,.025))
    tasks$working_slope_median[j] <- median(v)
    tasks$working_slope_q975[j] <- unname(quantile(v,.975))
    tasks$draws_completed[j] <- length(v)
  }
  tasks$seed <- seed
  write.csv(tasks,out,row.names=FALSE)
}
if(sys.nframe()==0L) {
  a <- commandArgs(trailingOnly=TRUE)
  if(length(a)!=3L) stop("Rscript date_draws.R coded.csv source_lineages.csv out.csv")
  date_draws(a[1],a[2],a[3])
}
