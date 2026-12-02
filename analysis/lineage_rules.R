# Base R interface to the same marker, calendar and interval definitions as lineage_rules.py.
rules_table <- read.delim(file.path(lineage_rule_dir, "lineage_rules.tsv"), quote="",
                          stringsAsFactors=FALSE, colClasses="character")
lineage_rules <- setNames(as.list(rules_table$value), rules_table$name)
rule_set <- function(key) strsplit(lineage_rules[[key]], ",", fixed=TRUE)[[1L]]
period_starts <- as.integer(rule_set("period_starts"))
period_last_year <- as.integer(lineage_rules$last_year)
ci_tail <- round((1 - as.numeric(lineage_rules$confidence)) / 2, 12)
ci_probs <- c(ci_tail, 1 - ci_tail)
flag <- function(hit, known) ifelse(known, as.integer(hit), NA_integer_)

calendar_period_titles <- function() {
  ends <- c(period_starts[-1L] - 1L, period_last_year)
  mapply(function(lo, hi) {
    if (hi < 0) sprintf("%d-%d BCE", -lo, -hi)
    else if (lo < 0) sprintf("%d BCE-%d CE", -lo, hi)
    else sprintf("%d-%d CE", lo, hi)
  }, period_starts, ends, USE.NAMES=FALSE)
}

period_for_year <- function(year) {
  period <- findInterval(year, period_starts)
  period[is.na(year) | year < period_starts[1L] | year > period_last_year] <- NA_integer_
  period
}

marker_flags <- function(mt, y, mt_full, y_branch, mt_called, y_called, source_resolved) {
  known_mt <- mt_called & grepl(lineage_rules$mt_macro_pattern, mt)
  known_y <- y_called & grepl(lineage_rules$y_macro_pattern, y) &
    !y %in% rule_set("excluded_y_macro") & !(y == "A" & y_branch %in% rule_set("excluded_y_branch"))
  mt_member <- mt %in% rule_set("mt_set")
  y_set <- rule_set("y_set")
  expanded <- paste0("^(", paste(rule_set("mt_expanded"), collapse="|"), ")([^0-9]|$)")
  r_known <- known_y & (y != "R" | (grepl(lineage_rules$r_resolved_pattern, y_branch) &
                                       !y_branch %in% rule_set("r_ambiguous")))
  data.frame(mt_set=flag(mt_member, known_mt),
             mt_expanded=if (source_resolved) flag(mt_member | grepl(expanded, mt_full), known_mt)
                         else rep(NA_integer_, length(mt)),
             y_with_q=flag(y %in% y_set, known_y),
             y_without_q=flag(y %in% setdiff(y_set, "Q"), known_y),
             y_r1ab=flag(y == "R" & y_branch %in% rule_set("r_target"), r_known))
}

named_lineage_membership <- function(d, key) {
  if (startsWith(key, "U")) {
    label <- d$mt_full
    known <- !is.na(d$mt_set) & !(d$mt_label == "U" & !grepl("^U[0-9]", label))
  } else {
    label <- d$y_family
    known <- if (key == "R2") !is.na(d$y_with_q) &
      !(d$y_label == "R" & !grepl("^R[0-9]", label)) else !is.na(d$y_r1ab)
  }
  flag(grepl(paste0("^", toupper(key), "([^0-9]|$)"), label), known)
}

percentile_interval <- function(draws) {
  unname(quantile(draws, ci_probs, type=as.integer(lineage_rules$percentile_type)))
}

site_bootstrap_weights <- function(n, draws) {
  stopifnot(n >= 2L, draws >= 2L)
  rmultinom(draws, size=n, prob=rep(1, n))
}

site_ratio_interval <- function(numerators, denominators, draws=9999L, weights=NULL) {
  stopifnot(length(numerators) == length(denominators), all(denominators > 0))
  if (is.null(weights)) weights <- site_bootstrap_weights(length(numerators), draws)
  percentile_interval(drop(crossprod(numerators, weights) / crossprod(denominators, weights)))
}
