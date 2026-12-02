# Individual-level review analyses. No individual records are written.
# Run from the repository root; see README.md in this directory.
is_true <- function(x) tolower(as.character(x)) %in% c("true", "1")
clean <- function(x) { x <- trimws(as.character(x)); x[is.na(x)] <- ""; x }
flag <- function(hit, known) ifelse(known, as.integer(hit), NA_integer_)
fraction <- function(k, n) ifelse(n > 0L, k/n, NA_real_)

prepare_records <- function(coded, source = NULL) {
  d <- coded
  stopifnot(!anyDuplicated(d$project_record_id),
            all(grepl("^B[1-8] ", d$analysis_bin)))
  d$b <- as.integer(substr(d$analysis_bin, 2, 2))
  d$year <- 1950 - d$date_bp
  d$site <- interaction(d$country, d$site_key, drop = TRUE)
  if (!is.null(source)) {
    fields <- c("project_record_id","mt_reported","mt_macro","y_macro","y_prefix")
    stopifnot(all(fields %in% names(source)), !anyDuplicated(source$project_record_id),
              setequal(d$project_record_id, source$project_record_id))
    s <- source[match(d$project_record_id, source$project_record_id), ]
    for (key in intersect(c("site_key","country","analysis_bin","study_key"), names(s))) {
      stopifnot(all(clean(s[[key]]) == clean(d[[key]])))
    }
    mt <- toupper(clean(s$mt_macro))
    y <- toupper(clean(s$y_macro))
    yp <- toupper(clean(s$y_prefix))
    mt_full <- toupper(clean(s$mt_reported))
    d$date_display <- if ("date_display" %in% names(s)) clean(s$date_display) else ""
    d$y_qualified <- if ("y_placement_status" %in% names(s)) clean(s$y_placement_status) == "source_qualifier" else NA
    d$mode <- "source_recovered"
  } else {
    mt <- toupper(clean(d$mt_category))
    y <- toupper(clean(d$y_category))
    yp <- toupper(clean(d$y_prefix_category))
    mt_full <- rep("", nrow(d))
    d$date_display <- ""
    d$y_qualified <- NA
    d$mode <- "pooled_only"
  }
  # Explicit label sets, not geographical assignments of individual people.
  mt_labels <- c("A","B","C","D","F","G","Y","Z")
  mt_known <- is_true(d$mt_called) & grepl("^(HV|[A-Z])$", mt)
  y_known <- is_true(d$y_called) & grepl("^[A-Z]$", y) & !y %in% c("P","F","K")
  d$mt_set <- flag(mt %in% mt_labels, mt_known)
  # M10, M11 and N9 are explicit named mt subclades visible in this catalogue.
  d$mt_expanded <- if (is.null(source)) rep(NA_integer_, nrow(d)) else
    flag(mt %in% mt_labels | grepl("^(M10|M11|N9)([^0-9]|$)", mt_full), mt_known)
  d$y_with_q <- flag(y %in% c("C","D","N","O","Q"), y_known)
  d$y_without_q <- flag(y %in% c("C","D","N","O"), y_known)
  # C/D/N/O sensitivity treats Q as outside the specified set, not as western.
  r_hit <- grepl("^R1[AB]", yp)
  r_ambiguous <- y == "R" & (yp %in% c("","OTHER","R","R1") |
                             !grepl("^R[0-9]", yp))
  d$y_r1ab <- flag(r_hit, y_known & !r_ambiguous)
  d$mt_label <- mt; d$y_label <- y
  d$mt_full <- mt_full; d$y_family <- yp
  d
}

# Only the first, calendar-year interval is interpreted. Raw 14C ages,
# accession numbers and combinations in the trailing parentheses are ignored.
display_bounds <- function(x) {
  s <- toupper(trimws(sub("[([](.*)$","",x)))
  s <- gsub("CAL", "", s, fixed=TRUE)
  rx <- "^([0-9]+)\\s*(BCE|CE)?\\s*-\\s*([0-9]+)\\s*(BCE|CE)$"
  fields <- regmatches(s,regexec(rx,s,perl=TRUE))
  val <- t(vapply(fields,function(f) {
    if(length(f)!=5L) return(c(NA_real_,NA_real_))
    e1 <- if(nzchar(f[3])) f[3] else f[5]
    a <- as.numeric(f[2]) * if(e1=="BCE") -1 else 1
    b <- as.numeric(f[4]) * if(f[5]=="BCE") -1 else 1
    if(a>b) return(c(NA_real_,NA_real_))
    c(a,b)
  },numeric(2)))
  colnames(val) <- c("lo","hi")
  val
}

site_pair_summary <- function(d, mt_col, y_col, B, seed) {
  keep <- d$molecular_sex == "M" & !is.na(d[[mt_col]]) & !is.na(d[[y_col]])
  a <- d[keep, ,drop=FALSE]
  out <- data.frame(n_men=nrow(a), n_sites=length(unique(a$site)),
                    both=0L, mt_only=0L, y_only=0L, neither=0L,
                    mt_fraction=NA_real_, y_fraction=NA_real_, y_minus_mt=NA_real_,
                    cluster_ci_low=NA_real_, cluster_ci_high=NA_real_,
                    equal_site_y_minus_mt=NA_real_, equal_site_ci_low=NA_real_,
                    equal_site_ci_high=NA_real_)
  if (!nrow(a)) return(out)
  m <- a[[mt_col]]; y <- a[[y_col]]
  out$both <- sum(m == 1 & y == 1); out$neither <- sum(m == 0 & y == 0)
  out$mt_only <- sum(m == 1 & y == 0); out$y_only <- sum(m == 0 & y == 1)
  out$mt_fraction <- mean(m); out$y_fraction <- mean(y); out$y_minus_mt <- mean(y-m)
  agg <- rowsum(cbind(delta=y-m, n=1L), droplevels(a$site), reorder = FALSE)
  shares <- agg[,"delta"]/agg[,"n"]; out$equal_site_y_minus_mt <- mean(shares)
  if (nrow(agg) < 2L || B < 2L) return(out)
  set.seed(seed)
  weights <- rmultinom(B, size = nrow(agg), prob = rep(1,nrow(agg)))
  theta <- drop(crossprod(agg[,"delta"], weights)/crossprod(agg[,"n"], weights))
  ci <- unname(quantile(theta,c(.025,.975)))
  out$cluster_ci_low <- ci[1]; out$cluster_ci_high <- ci[2]
  ci <- unname(quantile(drop(crossprod(shares,weights))/nrow(agg),c(.025,.975)))
  out$equal_site_ci_low <- ci[1]; out$equal_site_ci_high <- ci[2]
  out
}

# Participant-weighted linear probability projection. CR1 uses one score per site.
# Separate full-rank time columns are required; nuisance aliases are removed first.
fit_time <- function(d, marker, adjust, time_form, weighting="individual",
                     knots=c(-900,301), slope_year=NULL) {
  stopifnot(time_form %in% c("linear","piecewise"), is.numeric(knots), length(knots)>0L,
            all(is.finite(knots)), !is.unsorted(knots, strictly=TRUE),
            is.null(slope_year) || (length(slope_year)==1L && is.finite(slope_year)))
  a <- d[!is.na(d[[marker]]) & is.finite(d$year), ,drop=FALSE]
  if (adjust != "none") {
    a <- a[is.finite(a$latitude_0_1deg) & is.finite(a$longitude_0_1deg),,drop=FALSE]
  }
  ans <- data.frame(n=nrow(a), n_marker_set=sum(a[[marker]]), sites=length(unique(a$site)),
                    publications=length(unique(a$study_key)), periods=length(unique(a$b)),
                    min_year=if(nrow(a)) min(a$year) else NA_real_,
                    max_year=if(nrow(a)) max(a$year) else NA_real_, slope_per_1000y=NA_real_,
                    slope_ci_low=NA_real_, slope_ci_high=NA_real_, time_df=NA_integer_,
                    p_any_time=NA_real_, p_nonlinearity=NA_real_, reason="")
  fail <- function(reason) { ans$reason <- reason; ans }
  if (nrow(a)<12L || ans$sites<6L || length(unique(a$year))<4L ||
      min(sum(a[[marker]]), sum(1-a[[marker]]))<3L) return(fail("insufficient support"))
  t <- (a$year+900)/1000
  nuisance <- matrix(1, nrow(a), 1)
  if (adjust != "none") {
    nuisance <- cbind(nuisance, a$latitude_0_1deg, a$longitude_0_1deg)
    for (col in c("country", if (adjust == "geo_study") "study_key")) {
      if(length(unique(a[[col]]))>1) nuisance <- cbind(nuisance,model.matrix(~factor(a[[col]]))[, -1,drop=FALSE])
    }
  }
  q <- qr(nuisance)
  nuisance <- nuisance[,q$pivot[seq_len(q$rank)], drop=FALSE]
  time <- cbind(linear=t)
  if(time_form == "piecewise") {
    for (knot in knots) time <- cbind(time, pmax(0,(a$year-knot)/1000))
  }
  X <- cbind(nuisance, time)
  w <- if(weighting=="site_period") {
    1/as.numeric(ave(rep(1,nrow(a)),interaction(a$site,a$b,drop=TRUE),FUN=sum))
  } else rep(1,nrow(a))
  X <- X*sqrt(w)
  qx <- qr(X)
  if(qx$rank<ncol(X) || nrow(X)<=ncol(X)) return(fail("time contrasts not identifiable"))
  fit <- lm.fit(X, a[[marker]]*sqrt(w))
  scores <- rowsum(X*as.numeric(fit$residuals),droplevels(a$site),reorder=FALSE)
  bread <- tryCatch(chol2inv(chol(crossprod(X))), error=function(e) NULL)
  if(is.null(bread)) return(fail("singular information"))
  G <- nrow(scores); n <- nrow(X); p <- ncol(X)
  V <- (G/(G-1))*((n-1)/(n-p))*(bread %*% crossprod(scores) %*% bread)
  j <- seq.int(ncol(nuisance)+1L,p)
  wald <- function(j) {
    subV <- V[j,j,drop=FALSE]
    if(qr(subV)$rank<length(j) || any(diag(subV)<=0)) return(NA_real_)
    stat <- drop(crossprod(fit$coefficients[j],solve(subV,fit$coefficients[j])))/length(j)
    pf(stat,length(j),G-1L,lower.tail=FALSE)
  }
  ans$time_df <- length(j); ans$p_any_time <- wald(j)
  if(time_form=="piecewise") ans$p_nonlinearity <- wald(j[-1])
  if(time_form=="linear" || !is.null(slope_year)) {
    contrast <- if(time_form=="linear") 1 else c(1,as.numeric(slope_year>=knots))
    ans$slope_per_1000y <- sum(contrast * fit$coefficients[j])
    se <- sqrt(max(0,drop(crossprod(contrast,V[j,j,drop=FALSE] %*% contrast))))
    w <- qt(.975,G-1)*se
    ans$slope_ci_low <- ans$slope_per_1000y-w; ans$slope_ci_high <- ans$slope_per_1000y+w
  }
  if(is.na(ans$p_any_time)) ans$reason <- "cluster covariance singular"
  ans
}

add_publication_mt <- function(coded,s,overlay) {
  stopifnot(!is.null(s),!anyDuplicated(overlay$project_record_id),
            all(overlay$project_record_id %in% coded$project_record_id),
            !anyDuplicated(coded$project_record_id),!anyDuplicated(s$project_record_id))
  use <- is_true(overlay$primary_sensitivity_eligible)
  id <- overlay$project_record_id[use]
  label <- clean(overlay$mt_publication_reported[use])
  ci <- match(id,coded$project_record_id); si <- match(id,s$project_record_id)
  stopifnot(!anyNA(si),all(!is_true(coded$mt_called[ci])),all(clean(s$mt_reported[si])==""),
            all(grepl("^[A-Z][A-Za-z0-9]",label)))
  coded$mt_called[ci] <- TRUE
  s$mt_reported[si] <- label
  s$mt_macro[si] <- sub("^(HV|[A-Z]).*","\\1",label,perl=TRUE)
  list(coded=coded,source=s)
}

named_lineages <- function(d,cohorts) {
  rows <- list()
  for(country in sort(unique(d$country))) cohorts[[country]] <- which(d$country==country)
  for(region in names(cohorts)) for(k in 1:8) {
    u <- d[cohorts[[region]],,drop=FALSE]; u <- u[u$b==k,,drop=FALSE]
    for(key in c("U4","U5","U7","R1a","R1b","R2")) {
      if(startsWith(key,"U")) {
        called <- is_true(u$mt_called)
        fam <- u$mt_full
        hit <- grepl(paste0("^",key,"([^0-9]|$)"),fam)
        # An unresolved U call cannot decide membership of U4/U5/U7.
        known <- !is.na(u$mt_set) & !(u$mt_label=="U" & !grepl("^U[0-9]",fam))
      } else {
        called <- is_true(u$y_called)
        fam <- u$y_family
        hit <- grepl(paste0("^",toupper(key),"([^0-9]|$)"),fam)
        known <- if(key=="R2") !is.na(u$y_with_q) &
          !(u$y_label=="R" & !grepl("^R[0-9]",fam)) else !is.na(u$y_r1ab)
      }
      rows[[length(rows)+1L]] <- data.frame(region,period=paste0("B",k),lineage=key,
        records=nrow(u),calls=sum(called),classifiable=sum(known),count=sum(hit & known),
        fraction=fraction(sum(hit & known),sum(known)),sites=length(unique(u$site[known])),
        publications=length(unique(u$study_key[known])))
    }
  }
  do.call(rbind,rows)
}

run_review <- function(input, out, source=NULL, B=9999L, seed=20261201L, enrichment=NULL) {
  coded <- read.csv(input, check.names=FALSE, stringsAsFactors=FALSE)
  s <- if(is.null(source)) NULL else read.csv(source,check.names=FALSE,stringsAsFactors=FALSE)
  if (!is.null(enrichment)) {
    add <- add_publication_mt(coded,s,read.csv(enrichment,check.names=FALSE,stringsAsFactors=FALSE))
    coded <- add$coded; s <- add$source
  }
  d <- prepare_records(coded,s)
  if (!is.null(enrichment)) d$mode <- "source_plus_eligible_published_mt"
  cohorts <- list(five_countries=seq_len(nrow(d)),
                  Kazakhstan_Kyrgyzstan=which(d$country %in% c("Kazakhstan","Kyrgyzstan")))
  periods <- list(B1_3=1:3,B3=3L,B4_8=4:8,B4_5=4:5,B6_8=6:8,B8=8L)
  bins <- c(setNames(as.list(1:8),paste0("B",1:8)),periods[c("B1_3","B4_8","B4_5","B6_8")])
  markers <- c("mt_set",if (!is.null(s)) "mt_expanded","y_with_q","y_without_q","y_r1ab")
  freq <- list(); pairs <- list(); models <- list(); geo <- list(); dates <- list()
  support <- list(); restricted_pairs <- list(); source_dates <- list()
  collect <- function(acc,row) { acc[[length(acc)+1L]] <- row; acc }
  for(region in names(cohorts)) {
    g <- d[cohorts[[region]],,drop=FALSE]
    for(key in names(bins)) {
      u <- g[g$b %in% bins[[key]],,drop=FALSE]
      if(!nrow(u)) next
      for(m in markers) {
        called <- is_true(if (startsWith(m,"mt")) u$mt_called else u$y_called)
        v <- u[[m]]
        freq <- collect(freq,data.frame(region=region,period=key,marker_set=m,
          individuals=nrow(u), marker_calls=sum(called), classifiable=sum(!is.na(v)),
          unresolved_among_calls=sum(called & is.na(v)), set_members=sum(v,na.rm=TRUE),
          frequency=fraction(sum(v,na.rm=TRUE),sum(!is.na(v))),
          min_fraction_all_calls=fraction(sum(v,na.rm=TRUE),sum(called)),
          max_fraction_all_calls=fraction(sum(v,na.rm=TRUE)+sum(called & is.na(v)),sum(called)),
          sites=length(unique(u$site[!is.na(v)])), studies=length(unique(u$study_key[!is.na(v)]))))
      }
      for(vv in c("country","study_key")) {
        tt <- table(u[[vv]])
        geo <- collect(geo,data.frame(region=region,period=key,dimension=vv,
                             level=names(tt),records=as.integer(tt),denominator=nrow(u)))
      }
    }
    for(key in names(periods)) {
      uu <- g[g$b %in% periods[[key]],,drop=FALSE]
      for(mc in intersect(markers,c("mt_set","mt_expanded"))) for(yc in c("y_with_q","y_without_q")) {
        pairs <- collect(pairs,cbind(data.frame(region=region,period=key,mt_set=mc,y_set=yc),
                site_pair_summary(uu,mc,yc,B,seed)))
      }
    }
    for(m in markers) {
      for(scope in c("all_dates","direct_only",sort(unique(g$study_key)))) {
        u <- if(scope=="all_dates") g else if(scope=="direct_only") g[is_true(g$direct_date),] else g[g$study_key==scope,]
        if(!scope %in% c("all_dates","direct_only") && nrow(u)<20L) next
        for(adj in if(scope %in% c("all_dates","direct_only")) c("none","geo","geo_study") else c("geo")) {
          weights <- if(scope=="all_dates" && adj=="geo_study") c("individual","site_period") else "individual"
          for(form in c("linear","piecewise")) for(wt in weights) models <- collect(models,cbind(
            data.frame(region=region,marker_set=m,scope=scope,adjustment=adj,form=form,weighting=wt),
            fit_time(u,m,adj,form,wt)))
        }
      }
    }
    for(subset in c("all","direct","context_or_other")) {
      u <- if(subset=="all") g else if(subset=="direct") g[is_true(g$direct_date),] else g[!is_true(g$direct_date),]
      inner <- c(-2500,-1800,-900,-200,301,651,1001)
      if (!is.null(s)) for(edge in c("internal","plus_window_edges")) {
        cuts <- if(edge=="internal") inner else c(-3500,inner,1501)
        bounds <- display_bounds(u$date_display)
        good <- complete.cases(bounds)
        cross <- apply(bounds[good,,drop=FALSE],1L,function(x) any(x[1]<cuts & x[2]>=cuts))
        source_dates <- collect(source_dates,data.frame(region=region,subset=subset,
                boundaries=edge,n_records=nrow(u),intervals_parsed=sum(good),
                intervals_crossing=sum(cross),fraction=fraction(sum(cross),sum(good))))
      }
      for(mult in c(1,1.96,2)) for(edge in c("internal","plus_window_edges")) {
        cuts <- if(edge=="internal") inner else c(-3500,inner,1501)
        lo <- u$year-mult*u$date_sd_bp; hi <- u$year+mult*u$date_sd_bp
        ok <- is.finite(lo)&is.finite(hi)&u$date_sd_bp>=0
        cross <- vapply(seq_along(lo),function(i) if(!ok[i]) NA else any(lo[i]<cuts & hi[i]>=cuts),logical(1))
        dates <- collect(dates,data.frame(region=region,subset=subset,multiplier=mult,boundaries=edge,
            n_records=nrow(u),n_with_sd=sum(ok),n_cross=sum(cross,na.rm=TRUE),
            fraction=fraction(sum(cross,na.rm=TRUE),sum(ok))))
      }
    }
    u <- g[g$b>=4 & g$molecular_sex=="M",]
    restrictions <- list(all=rep(TRUE,nrow(u)), direct=is_true(u$direct_date),
       strict_qc=is_true(u$strict_qc),
       both_kin_representatives=is_true(u$kin_representative_mt) & is_true(u$kin_representative_y))
    if(!is.null(s)) restrictions$unqualified_y <- !u$y_qualified
    for(rule in names(restrictions)) {
      a <- u[which(restrictions[[rule]]),,drop=FALSE]
      for(mc in intersect(markers,c("mt_set","mt_expanded"))) for(yc in c("y_with_q","y_without_q")) {
        restricted_pairs <- collect(restricted_pairs,cbind(data.frame(region=region,period="B4_8",
            restriction=rule,mt_set=mc,y_set=yc),site_pair_summary(a,mc,yc,B,seed)))
      }
    }
    for(st in c("all",sort(unique(u$study_key)))) {
      a <- if(st=="all")u else u[u$study_key!=st,]
      for(mc in intersect(markers,c("mt_set","mt_expanded"))) {
        support <- collect(support,cbind(data.frame(region=region,
            omitted=if(st=="all") "none" else st,mt_set=mc,y_set="y_with_q"),
            site_pair_summary(a,mc,"y_with_q",B,seed)))
      }
    }
  }
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  tables <- list(period_frequencies=freq, paired_male_contrasts=pairs,
                 continuous_time=models, geography_study_counts=geo,
                 date_boundary_sensitivity=dates, paired_leave_one_study=support,
                 paired_sample_restrictions=restricted_pairs)
  if (!is.null(s)) tables$published_date_intervals <- source_dates
  if (!is.null(s)) tables$named_lineage_frequencies <- list(named_lineages(d,cohorts))
  for(nm in names(tables)) {
    x <- do.call(rbind,tables[[nm]]); x$source_basis <- d$mode[1]
    write.csv(x,file.path(out,paste0(nm,".csv")),row.names=FALSE,na="")
  }
  manifest <- data.frame(input=basename(c(input,source,enrichment)),
                         md5=unname(tools::md5sum(c(input,source,enrichment))),B=B,seed=seed,
                         r_version=as.character(getRversion()),source_basis=d$mode[1])
  write.csv(manifest,file.path(out,"run_inputs.csv"),row.names=FALSE)
}

if (sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if (!length(args) %in% 2:4) stop("Usage: Rscript review.R coded.csv output_directory [source_lineages.csv [mt_publication_crosswalk.csv]]")
  run_review(args[1],args[2],if(length(args)>=3L) args[3] else NULL,
             enrichment=if(length(args)==4L) args[4] else NULL)
}
