# Stage 1, temporal and lineage-definition checks in the AADR reference sample.
# Run from any directory: Rscript trend.R --repo PATH --out PATH
# Dependencies: base R and this project's existing lineage and time functions.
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
  d[d$country %in% c("Kazakhstan","Kyrgyzstan"),]
}

marker_sets <- function(d) {
  labels <- c("A","B","C","D","F","G","Y","Z")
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
        w <- rmultinom(9999L,sites,rep(1,sites))
        sampled <- drop(crossprod(site[,"k"],w)/crossprod(site[,"n"],w))
        ci <- unname(quantile(sampled,c(.025,.975)))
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
  sparse <- form=="piecewise" && (min(support$sites_before,support$sites_after)<2L ||
            min(length(unique(year[year<knot])),length(unique(year[year>=knot])))<2L)
  halves <- if (form=="linear") "after" else c("before","after")
  lapply(halves,function(segment) {
    model <- fit_time(d,marker,"geo_study",form,knots=knot,
                      slope_year=if(segment=="before") knot-1 else knot+1)
    if (sparse) {
      model[c("slope_per_1000y","slope_ci_low","slope_ci_high","p_any_time","p_nonlinearity")] <- NA_real_
      model$reason <- "two segments lack distinct site/date support on both sides; see later-only fit"
    }
    data.frame(population,set=marker,form=form,knot=knot,segment,
               model[c("n","sites","publications","periods","min_year","max_year","n_marker_set")],
               support, slope_pp_per_millennium=100*model$slope_per_1000y,
               low_pp=100*model$slope_ci_low,high_pp=100*model$slope_ci_high,
               p_any_time=model$p_any_time,p_difference_slopes=model$p_nonlinearity,
               reason=model$reason)
  })
}

logistic_estimates <- function(d,marker,knot) {
  u <- d[!is.na(d[[marker]]) & is.finite(d$year) & is.finite(d$latitude_0_1deg) &
         is.finite(d$longitude_0_1deg),]
  # A study with a constant binary outcome has a diverging logistic intercept;
  # its observations carry no information on the time slopes at the likelihood
  # supremum. Remove only those studies, identified before fitting the model.
  informative <- tapply(u[[marker]],u$study_key,function(y) length(unique(y))==2L)
  z <- u[u$study_key %in% names(informative)[informative],]
  group <- droplevels(z$site)
  n <- nrow(z); g <- nlevels(group)
  ans <- data.frame(knot=knot,segment=c("before","after"),n_complete=nrow(u),
                    n_used=n,sites_used=g,studies_used=sum(informative),
                    constant_studies_removed=sum(!informative),cases=sum(z[[marker]]),
                    odds_ratio=NA_real_,or_low=NA_real_,or_high=NA_real_,
                    p_difference_log_odds_slopes=NA_real_,reason="")
  fail <- function(reason) { ans$reason <- reason; ans }
  if (n<12 || g<6 || length(unique(z$year))<4) return(fail("insufficient support"))
  nuisance <- cbind(intercept=1,lat=z$latitude_0_1deg-mean(z$latitude_0_1deg),
                    lon=z$longitude_0_1deg-mean(z$longitude_0_1deg))
  for (term in c("country","study_key")) if (length(unique(z[[term]]))>1)
    nuisance <- cbind(nuisance,model.matrix(~factor(z[[term]]))[,-1,drop=FALSE])
  q <- qr(nuisance); nuisance <- nuisance[,q$pivot[seq_len(q$rank)],drop=FALSE]
  time <- (z$year-knot)/1000
  x <- cbind(nuisance,time=time,hinge=pmax(time,0)); p <- ncol(x)
  if(qr(x)$rank!=p || n<=p) return(fail("time contrast not identifiable"))
  issues <- character()
  fit <- withCallingHandlers(glm.fit(x,z[[marker]],family=binomial(),control=glm.control(maxit=80L)),
    warning=function(w) { issues <<- c(issues,conditionMessage(w)); invokeRestart("muffleWarning") })
  mu <- fit$fitted.values
  if(!fit$converged || fit$rank!=p || length(issues)>0 ||
     any(!is.finite(fit$coefficients))) return(fail("nonconvergence or separation"))
  h <- crossprod(x,x*(mu*(1-mu)))
  bread <- tryCatch(chol2inv(chol(h)),error=function(e) NULL)
  if(is.null(bread) || rcond(h)<1e-12) return(fail("ill-conditioned observed information"))
  scores <- rowsum(x*(z[[marker]]-mu),group,reorder=TRUE)
  v <- (g/(g-1))*((n-1)/(n-p))*(bread %*% crossprod(scores) %*% bread)
  j <- (p-1):p
  beta <- fit$coefficients[j]; covb <- v[j,j,drop=FALSE]
  if(any(!is.finite(covb)) || min(diag(covb))<=0) return(fail("unestimable cluster variance"))
  cmat <- rbind(c(1,0),c(1,1)); b <- drop(cmat%*%beta)
  se <- sqrt(diag(cmat%*%covb%*%t(cmat)))
  if(any(!is.finite(se))) return(fail("unestimable cluster variance"))
  critical <- qt(.975,g-1)
  ans$odds_ratio <- exp(b); ans$or_low <- exp(b-critical*se); ans$or_high <- exp(b+critical*se)
  ans$p_difference_log_odds_slopes <- 2*pt(-abs(beta[2]/sqrt(covb[2,2])),g-1)
  ans
}

validation_counts <- function(repo) {
  # Public aggregate counters preserve the original call rules in all source
  # scenarios. Exact subtraction isolates the additional records without
  # exposing any per-person data or inflating a cohort by counting it twice.
  path <- file.path(repo,"analysis_extensions/manuscript_revision/results/mt_fractions.csv")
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
