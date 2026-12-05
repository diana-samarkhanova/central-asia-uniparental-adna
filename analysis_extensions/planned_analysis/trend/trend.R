# H1: mtDNA lineage frequencies through time in Kazakhstan and Kyrgyzstan.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L || args[1] != "--repo" || args[3] != "--out")
  stop("Usage: Rscript trend.R --repo PATH --out PATH")
repo <- normalizePath(args[2], mustWork=TRUE)
out <- args[4]
if (!dir.exists(out)) dir.create(out, recursive=TRUE)
source(file.path(repo, "analysis_extensions/review_trajectories/review.R"))

tab <- function(rows, filename) {
  write.csv(do.call(rbind, rows), file.path(out, filename), row.names=FALSE, na="")
}
get_data <- function() {
  raw <- read.csv(file.path(repo,"data/derived/central_asia_analysis_input_v1.csv"),
                  stringsAsFactors=FALSE)
  source <- read.csv(file.path(repo,"analysis_extensions/source_lineages/results/source_lineages.csv"),
                     stringsAsFactors=FALSE)
  ix <- match(raw$project_record_id, source$project_record_id)
  d <- prepare_records(raw,source)
  stopifnot(!anyNA(ix))
  d$gnecchi2021 <- grepl("10[.]1126/sciadv[.]abe4414",source$publication_doi[ix],
                        ignore.case=TRUE,fixed=FALSE)
  if (!any(d$gnecchi2021))
    stop("Gnecchi-Ruscone 2021 DOI not present in source table")
  d[d$country %in% rule_set("north"),]
}

marker_sets <- function(d) {
  labels <- rule_set("mt_set")
  sets <- data.frame(mt8=d$mt_set, mt11=d$mt_expanded)
  known <- !is.na(d$mt_set)
  for (m in c("D","F","D_F")) {
    keep <- strsplit(m, "_",fixed=TRUE)[[1L]]
    sets[[m]] <- flag(d$mt_label %in% keep,known)
  }
  for (label in labels) {
    sets[[paste0("omit_",label)]] <- flag(d$mt_label %in% setdiff(labels,label),known)
  }
  sets
}

period_estimates <- function(u, set_name, population) {
  z <- u[!is.na(u[[set_name]]),]
  lapply(1:8,function(b) {
    a <- z[z$b==b,]
    n <- nrow(a); k <- sum(a[[set_name]])
    sites <- length(unique(a$site))
    ci <- c(NA_real_,NA_real_)
    if (sites>=3) {
      site <- rowsum(cbind(k=a[[set_name]],n=rep(1,n)),droplevels(a$site),reorder=TRUE)
      if (length(unique(site[,"k"]/site[,"n"]))>1L) {
        set.seed(20261202)
        ci <- site_ratio_interval(site[,"k"], site[,"n"], draws=9999L)
      }
    }
    data.frame(population,set=set_name,period=paste0("B",b),count=k,n=n,sites=sites,
               frequency=fraction(k,n),site_boot_low=ci[1],site_boot_high=ci[2])
  })
}

counts_for <- function(d, marker, knot) {
  a <- d[!is.na(d[[marker]]) & is.finite(d$year) &
         is.finite(d$latitude_0_1deg) & is.finite(d$longitude_0_1deg),]
  before <- a$year < knot
  data.frame(n_before=sum(before), cases_before=sum(a[[marker]][before]),
             sites_before=length(unique(a$site[before])),
             n_after=sum(!before), cases_after=sum(a[[marker]][!before]),
             sites_after=length(unique(a$site[!before])))
}

linear_estimates <- function(d, marker, population, knot, form="piecewise") {
  support <- counts_for(d,marker,knot)
  classifiable <- !is.na(d[[marker]]) & is.finite(d$year) &
                  is.finite(d$latitude_0_1deg) & is.finite(d$longitude_0_1deg)
  year <- d$year[classifiable]
  sparse <- c(before = support$sites_before < 2L || length(unique(year[year < knot])) < 2L,
              after = support$sites_after < 2L || length(unique(year[year >= knot])) < 2L)
  halves <- if (form=="linear") "after" else c("before","after")
  lapply(halves,function(segment) {
    model <- fit_time(d,marker,"geo_study",form,knots=knot,
                      slope_year=if(segment=="before") knot-1 else knot+1)
    if (form == "piecewise" && any(sparse)) {
      model[c("slope_per_1000y","slope_ci_low","slope_ci_high","p_any_time","p_nonlinearity")] <- NA_real_
      model$reason <- paste("fewer than two sites or two distinct dates",
                            paste(names(sparse)[sparse], collapse=" and "), "the knot")
    }
    data.frame(population,set=marker,form=form,knot=knot,segment,
               model[c("n","sites","publications","periods","min_year","max_year","n_marker_set")],
               support, slope_pp_per_millennium=100*model$slope_per_1000y,
               low_pp=100*model$slope_ci_low,high_pp=100*model$slope_ci_high,
               p_any_time=model$p_any_time,p_difference_slopes=model$p_nonlinearity,
               reason=model$reason)
  })
}

logistic_estimates <- function(d, marker, knot) {
  complete <- d[!is.na(d[[marker]]) & is.finite(d$year) &
                is.finite(d$latitude_0_1deg) & is.finite(d$longitude_0_1deg), ]
  # A study in which everyone has the same outcome has an infinite fitted intercept.
  informative <- tapply(complete[[marker]], complete$study_key,
                        function(y) length(unique(y)) == 2L)
  sample <- complete[complete$study_key %in% names(informative)[informative], ]
  site <- droplevels(sample$site)
  n <- nrow(sample)
  n_sites <- nlevels(site)
  result <- data.frame(
    knot=knot, segment=c("before", "after"), n_complete=nrow(complete),
    n_used=n, sites_used=n_sites, studies_used=sum(informative),
    constant_studies_removed=sum(!informative), cases=sum(sample[[marker]]),
    odds_ratio=NA_real_, or_low=NA_real_, or_high=NA_real_,
    p_difference_log_odds_slopes=NA_real_, reason=""
  )
  fail <- function(reason) {
    result$reason <- reason
    result
  }
  if (n < 12 || n_sites < 6 || length(unique(sample$year)) < 4)
    return(fail("insufficient support"))

  adjustment <- cbind(intercept=1,
                      lat=sample$latitude_0_1deg - mean(sample$latitude_0_1deg),
                      lon=sample$longitude_0_1deg - mean(sample$longitude_0_1deg))
  for (term in c("country", "study_key")) {
    if (length(unique(sample[[term]])) > 1) {
      indicators <- model.matrix(~factor(sample[[term]]))[, -1, drop=FALSE]
      adjustment <- cbind(adjustment, indicators)
    }
  }
  # Country and study indicators can be collinear in a regional sample.
  q <- qr(adjustment)
  adjustment <- adjustment[, q$pivot[seq_len(q$rank)], drop=FALSE]
  time <- (sample$year - knot) / 1000
  x <- cbind(adjustment, time=time, hinge=pmax(time, 0))
  p <- ncol(x)
  if (qr(x)$rank != p || n <= p) return(fail("time contrast not identifiable"))

  issues <- character()
  fit <- withCallingHandlers(
    glm.fit(x, sample[[marker]], family=binomial(), control=glm.control(maxit=80L)),
    warning=function(w) {
      issues <<- c(issues, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  if (!fit$converged || fit$rank != p || length(issues) > 0 ||
      any(!is.finite(fit$coefficients))) return(fail("nonconvergence or separation"))

  # Cluster the score contributions by site and apply the CR1 small-sample correction.
  mu <- fit$fitted.values
  information <- crossprod(x, x * (mu * (1 - mu)))
  bread <- tryCatch(chol2inv(chol(information)), error=function(e) NULL)
  if (is.null(bread) || rcond(information) < 1e-12)
    return(fail("ill-conditioned observed information"))
  site_scores <- rowsum(x * (sample[[marker]] - mu), site, reorder=TRUE)
  correction <- (n_sites / (n_sites - 1)) * ((n - 1) / (n - p))
  covariance <- correction * (bread %*% crossprod(site_scores) %*% bread)

  time_terms <- (p - 1):p
  beta <- fit$coefficients[time_terms]
  time_cov <- covariance[time_terms, time_terms, drop=FALSE]
  if (any(!is.finite(time_cov)) || min(diag(time_cov)) <= 0)
    return(fail("unestimable cluster variance"))

  # Before the knot the slope is beta_time. After the knot it is beta_time + beta_hinge.
  contrasts <- rbind(c(1, 0), c(1, 1))
  slopes <- drop(contrasts %*% beta)
  se <- sqrt(diag(contrasts %*% time_cov %*% t(contrasts)))
  if (any(!is.finite(se))) return(fail("unestimable cluster variance"))
  critical <- qt(ci_probs[2], n_sites - 1)
  result$odds_ratio <- exp(slopes)
  result$or_low <- exp(slopes - critical * se)
  result$or_high <- exp(slopes + critical * se)
  result$p_difference_log_odds_slopes <- 2 * pt(-abs(beta[2] / sqrt(time_cov[2, 2])), n_sites - 1)
  result
}

validation_counts <- function(repo) {
  # Subtract the marker-completed AADR cohort from the expanded sample to
  # count the additional individuals in each period.
  path <- file.path(repo,"figures/results/mt_fractions.csv")
  original <- read.csv(path,stringsAsFactors=FALSE)
  scenarios <- list(AADR=c("AADR"), eligible_mt_same_people=c("AADR_plus_21_mt"),
     additional_only=c("expanded_65","AADR_plus_21_mt_and_Berel_sex_Y"),
     additional_only_excluding_possible_duplicates=c("expanded_exclude_2_possible_duplicates",
                                                      "AADR_plus_21_mt_and_Berel_sex_Y"),
     complete_expansion="expanded_65",
     complete_excluding_possible_duplicates="expanded_exclude_2_possible_duplicates")
  lapply(names(scenarios),function(s) {
    source <- scenarios[[s]]
    bins <- c("B3","B4","B6-8")
    totals <- c("mt_members","mt_classifiable")
    get <- function(j) {
      selected <- original[original$scenario==j,]
      selected <- selected[match(bins,selected$period),]
      stopifnot(!anyNA(selected$period))
      as.matrix(selected[,totals,drop=FALSE])
    }
    a <- get(source[1L])
    if(length(source)==2L) a <- a-get(source[2L])
    stopifnot(all(a>=0),all(a[,1]<=a[,2]))
    value <- fraction(a[,1],a[,2])
    data.frame(population=s,baseline_period="B3",comparison_period=bins[-1L],
         n_B3=a[1,2],mt8_B3=a[1,1],n_later=a[-1L,2],mt8_later=a[-1L,1],
         fraction_B3=value[1],fraction_later=value[-1L],
         difference_pp=100*(value[-1L]-value[1L]),
         interpretation=ifelse(is.na(value[-1L]-value[1L]),"no classifiable mtDNA in a comparison period",
                               "descriptive; source series and contrast were previously examined"))
  })
}

run_trend <- function() {
  north <- get_data()
  sets <- marker_sets(north)
  d <- cbind(north,sets)
  groups <- list(KZ_KG=d,Kazakhstan=d[d$country=="Kazakhstan",],
                 Gnecchi_Ruscone_2021=d[d$gnecchi2021,])
  profiles <- list(); slopes <- list(); logistic <- list()
  for (pop in names(groups)) {
    u <- groups[[pop]]
    for (s in if(pop=="KZ_KG") names(sets) else "mt8") {
      profiles <- c(profiles,period_estimates(u,s,pop))
      for (k in if(s=="mt8" && pop=="KZ_KG") c(-1200,-900,-600) else -900)
        slopes <- c(slopes,linear_estimates(u,s,pop,k))
      if (s=="mt8" && pop!="KZ_KG") {
        # Restricted late-time linear slope is identifiable even if there are
        # too few early dates in this study to identify a change in slope.
        later <- u[is.finite(u$year) & u$year>=-900,]
        slopes <- c(slopes,linear_estimates(later,s,pop,-900,"linear"))
      }
    }
  }
  # These two sites have conflicting published coordinates.
  omit_sites <- d[!d$site_key %in% c("SITE0011", "SITE0024"), ]
  slopes <- c(slopes, linear_estimates(omit_sites, "mt8", "KZ_KG_without_Berel_Eleke_Sazy", -900))
  for (k in c(-1200,-900,-600)) logistic[[length(logistic)+1L]] <- logistic_estimates(d,"mt8",k)
  two_knots <- fit_time(d,"mt8","geo_study","piecewise",knots=c(-900,301))
  tab(list(data.frame(knots="-900,301",two_knots[c("n","sites","publications","time_df",
               "p_any_time","p_nonlinearity","reason")])), "trend_two_knots.csv")
  tab(validation_counts(repo),"trend_validation_contrasts.csv")
  tab(profiles,"trend_period_frequencies.csv")
  tab(slopes,"trend_linear_probability.csv")
  tab(logistic,"trend_logistic.csv")
}
if (sys.nframe()==0L) run_trend()
