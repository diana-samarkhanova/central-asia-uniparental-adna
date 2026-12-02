# Run from repository root: Rscript analysis_extensions/review_trajectories/test_review.R
source("analysis_extensions/review_trajectories/review.R")
stopifnot(identical(period_for_year(c(-3500, -901, -900, 300, 301, 1500, 1501)),
                    c(1L, 3L, 4L, 5L, 6L, 8L, NA_integer_)),
          isTRUE(all.equal(percentile_interval(1:4), c(1.075, 3.925))))
classified <- marker_flags(c("A", "A", "A"), c("A", "R", "R"), rep("A1", 3),
                           c("A1", "R1", "R1B"), rep(TRUE, 3), rep(TRUE, 3), TRUE)
stopifnot(all(classified$mt_set == 1L), identical(classified$y_r1ab, c(NA_integer_, NA_integer_, 1L)))
base <- data.frame(project_record_id=LETTERS[1:5], country="X",site_key=c("1","1","2","2","3"),
  analysis_bin="B3 third",molecular_sex=c("M","F","M","M","M"),date_bp=3000L,
  mt_called=c(TRUE,TRUE,TRUE,TRUE,FALSE),y_called=c(TRUE,FALSE,TRUE,TRUE,TRUE),
  mt_category=c("Other","D","U","H",""),y_category=c("N","","Q","R","P"),
  y_prefix_category=c("N","","Q1a","R1b","Other"))
src <- data.frame(project_record_id=LETTERS[1:5],mt_macro=c("Z","D","U","H",""),
  mt_reported=c("Z1a","D4","U2","H3",""),y_macro=c("N","","Q","R","P"),
  y_prefix=c("N","","Q1a","R1b","P1"))
rec <- prepare_records(base, src[5:1,])
stopifnot(identical(rec$mt_set,c(1L,1L,0L,0L,NA_integer_)),
          is.na(prepare_records(base)$mt_set[1]), is.na(rec$y_with_q[5]),
          rec$y_with_q[3]==1L, rec$y_without_q[3]==0L,rec$y_r1ab[4]==1L)
bad <- src;bad$project_record_id[5] <- bad$project_record_id[1]
stopifnot(inherits(try(prepare_records(base,bad),silent=TRUE),"try-error"))
source_named <- src
source_named$mt_reported <- c("Z1a","D4","U5b2","H3","")
source_named$y_prefix <- c("N","","Q1a","R1b","P1")
tab <- named_lineages(prepare_records(base,source_named), list(all=1:5))
check <- subset(tab,region=="all" & period=="B3")
stopifnot(check$count[check$lineage=="U5"]==1,check$classifiable[check$lineage=="U5"]==4,
          check$count[check$lineage=="R1b"]==1,
          all(is.na(subset(tab,period=="B8")$fraction)))
overlay <- data.frame(project_record_id="E",mt_publication_reported="C4a1",primary_sensitivity_eligible=TRUE)
en <- add_publication_mt(base,src,overlay)
stopifnot(prepare_records(en$coded,en$source)$mt_set[5]==1L,
          identical(en$coded$molecular_sex,base$molecular_sex),
          is.na(prepare_records(en$coded,en$source)$y_with_q[5]),
          inherits(try(add_publication_mt(en$coded,en$source,overlay),silent=TRUE),"try-error"))
pair <- site_pair_summary(rec,"mt_set","y_with_q",999,17)
stopifnot(pair$n_men==3, pair$n_sites==2, pair$both==1, pair$neither==1,
          pair$mt_only==0, pair$y_only==1, abs(pair$y_minus_mt-1/3)<1e-12,
          abs(pair$equal_site_y_minus_mt-1/4)<1e-12,
          identical(pair,site_pair_summary(rec,"mt_set","y_with_q",999,17)))
# No inference on one site; a Y call alone can never enter the paired contrast.
one <- subset(rec,site_key=="1")
stopifnot(is.na(site_pair_summary(one,"mt_set","y_with_q",99,1)$cluster_ci_low))
bb <- display_bounds(c("3516-3371 calBCE (4667 BP)","454-530 calCE",
            "150 calBCE - 75 calCE","15 BCE - 3 CE","undated","1200-1500 BCE"))
stopifnot(all(bb[1,]==c(-3516,-3371)), all(bb[2,]==c(454,530)),all(bb[3,]==c(-150,75)),
          all(bb[4,]==c(-15,3)),all(is.na(bb[5:6,])))
toy <- expand.grid(site=factor(seq_len(22)),phase=1:5)
toy$year <- (-3100+toy$phase*800)+as.integer(toy$site)
toy$b <- toy$phase;toy$study_key <- paste0("S",as.integer(toy$site)%%3)
toy$country <- paste0("C",as.integer(toy$site)%%2)
toy$latitude_0_1deg <- 30+as.integer(toy$site)
toy$longitude_0_1deg <- 70+sin(as.integer(toy$site))
toy$mark <- as.integer((as.integer(toy$site)+2L*toy$phase)%%7 < toy$phase)
f <- fit_time(toy,"mark","none","linear"); g <- fit_time(toy,"mark","geo_study","piecewise")
expected <- coef(lm(mark~I((year+900)/1000),data=toy))[2]
stopifnot(abs(f$slope_per_1000y-expected)<1e-10, is.finite(f$p_any_time),
          f$sites==22, f$slope_ci_low<f$slope_ci_high, g$time_df==3,
          is.finite(g$p_nonlinearity),fit_time(toy[1:5,],"mark","none","linear")$reason!="")
cat("Trajectory tests passed.\n")
