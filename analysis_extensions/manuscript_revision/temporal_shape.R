# Reproduce the retrospective mtDNA trajectory and check two textual statements.
# Run from any directory: Rscript temporal_shape.R --repo CHECKOUT --out DIRECTORY
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L || args[1] != "--repo" || args[3] != "--out") {
  stop("Usage: Rscript temporal_shape.R --repo CHECKOUT --out DIRECTORY")
}
repo <- normalizePath(args[2], mustWork=TRUE)
out <- args[4]
if (!dir.exists(out)) dir.create(out, recursive=TRUE)
source(file.path(repo, "analysis_extensions/review_trajectories/review.R"))
coded <- read.csv(file.path(repo, "data/derived/central_asia_analysis_input_v1.csv"),
                  stringsAsFactors=FALSE)
source_dir <- file.path(repo, "analysis_extensions/source_lineages/results")
lineages <- read.csv(file.path(source_dir, "source_lineages.csv"), stringsAsFactors=FALSE)
overlay <- read.csv(file.path(source_dir, "mt_publication_crosswalk.csv"), stringsAsFactors=FALSE)
augmented <- add_publication_mt(coded, lineages, overlay)
base <- prepare_records(coded, lineages)
restored <- prepare_records(augmented$coded, augmented$source)
approximate_ids <- lineages$project_record_id[lineages$coordinate_status=="approximate_from_locality"]
cohorts <- list(AADR=base, AADR_plus_eligible_mt=restored,
                AADR_plus_eligible_mt_omit_estimated_location=restored[!restored$project_record_id %in% approximate_ids, ])
write_table <- function(x, name) write.csv(x, file.path(out, name), row.names=FALSE, na="")

profiles <- list()
models <- list()
for (basis in names(cohorts)) {
  d <- cohorts[[basis]]
  north <- d[d$country %in% c("Kazakhstan","Kyrgyzstan"), ]
  for (b in 1:8) {
    z <- north[north$b==b & !is.na(north$mt_set), ]
    profiles[[length(profiles)+1L]] <- data.frame(
      basis=basis, analysis_bin=unique(z$analysis_bin),
      numerator=sum(z$mt_set), denominator=nrow(z), fraction=mean(z$mt_set),
      sites=length(unique(z$site)), publications=length(unique(z$study_key))
    )
  }
  # The calendar hinges are previous study-bin edges. The one-hinge reduction
  # and its slopes are retrospective. Dates here follow year = 1950 - date_bp.
  add_model <- function(form, label, segment, knots=c(-900,301), year=NULL) {
    fit <- fit_time(north, "mt_set", "geo_study", form, knots=knots, slope_year=year)
    cbind(data.frame(basis=basis, model=label, segment=segment),
          fit[c("n","sites","publications","slope_per_1000y","slope_ci_low","slope_ci_high",
                "time_df","p_any_time","p_nonlinearity","reason")])
  }
  models <- c(models, list(
    add_model("linear","linear","all_years"),
    add_model("piecewise","one_hinge_900_BCE","before_900_BCE", -900, -1000),
    add_model("piecewise","one_hinge_900_BCE","after_900_BCE", -900, 0),
    add_model("piecewise","two_hinges_900_BCE_301_CE","before_900_BCE", year=-1000),
    add_model("piecewise","two_hinges_900_BCE_301_CE","900_BCE_to_301_CE", year=0),
    add_model("piecewise","two_hinges_900_BCE_301_CE","after_301_CE", year=400)
  ))
}
write_table(do.call(rbind, profiles), "mt_period_profile.csv")
write_table(do.call(rbind, models), "mt_time_models.csv")

kz <- base[base$country=="Kazakhstan" & base$b==3L, ]
write_table(data.frame(country="Kazakhstan", analysis_bin=unique(kz$analysis_bin),
                       participants=nrow(kz), dated=sum(is.finite(kz$year)),
                       older_than_1300_BCE=sum(kz$year < -1300), at_1300_BCE=sum(kz$year == -1300),
                       younger_than_1300_BCE=sum(kz$year > -1300)),
            "bronze_interval_dates.csv")

# Match the original all-calls turnover denominator, not a particular Y-lineage set.
y <- base[is_true(base$y_called) & base$b %in% 2:3, ]
source_idx <- match(y$project_record_id, lineages$project_record_id)
y$locality <- lineages$locality[source_idx]
shared <- intersect(as.character(y$site[y$b==2L]), as.character(y$site[y$b==3L]))
site_summary <- lapply(sort(shared), function(site) {
  a <- y[y$site==site, ]
  data.frame(country=unique(a$country), site_key=unique(a$site_key),
             locality=paste(sort(unique(a$locality)), collapse=" | "),
             y_calls_B2=sum(a$b==2L), y_calls_B3=sum(a$b==3L))
})
write_table(do.call(rbind, site_summary), "shared_y_sites_b2_b3.csv")
