# Optional private-input supplement. Uses study-site aggregate counts, and
# emits publication/period totals and site-bootstrap contrasts, without IDs.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=4L || args[1]!="--data" || args[3]!="--out")
  stop("Usage: Rscript additional_h1.R --data additional_site_counts.csv --out OUTPUT")
path <- args[2]; output <- args[4]
if(!dir.exists(output)) dir.create(output,recursive=TRUE)
d <- read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(all(c("publication","country","bin_number","site_block","mt_class",
                "possible_duplicate","count") %in% names(d)))
d <- d[d$country %in% c("Kazakhstan","Kyrgyzstan") &
       d$mt_class %in% c("MT8","other"),]
d$hit <- d$count*(d$mt_class=="MT8")
d$site <- paste(d$country,d$site_block,sep="|")
interval <- function(x) unname(quantile(x,c(.025,.975),names=FALSE))
sources <- list(); contrasts <- list()
for (keep_duplicates in c(TRUE,FALSE)) {
  a <- if (keep_duplicates) d else d[d$possible_duplicate==0,]
  for (b in sort(unique(a$bin_number))) for (pub in unique(a$publication[a$bin_number==b])) {
    z <- a[a$bin_number==b & a$publication==pub,]
    sources[[length(sources)+1L]] <- data.frame(keep_duplicates,period=paste0("B",b),
      publication=pub,sites=length(unique(z$site)),mt8=sum(z$hit),classifiable=sum(z$count))
  }
  for (e in list(4L,6:8)) {
    z <- a[a$bin_number %in% c(3L,e),]
    counts <- rowsum(cbind(k1=z$hit*(z$bin_number==3L),n1=z$count*(z$bin_number==3L),
                           k2=z$hit*(z$bin_number!=3L),n2=z$count*(z$bin_number!=3L)),
                     z$site,reorder=TRUE)
    s <- colSums(counts)
    sites1 <- sum(counts[,"n1"]>0); sites2 <- sum(counts[,"n2"]>0)
    f1 <- s[1]/s[2]; f2 <- if (s[4]>0) s[3]/s[4] else NA_real_
    record <- data.frame(keep_duplicates,comparison=if(length(e)==1L) "B4_minus_B3" else "B6-8_minus_B3",
             k1=unname(s[1]),n1=unname(s[2]),sites1,k2=unname(s[3]),n2=unname(s[4]),sites2,
             difference_pp=100*unname(f2-f1),low_pp=NA_real_,high_pp=NA_real_,
             finite_draws=NA_integer_,reason="")
    if(min(sites1,sites2)>=3L) {
      # Pool the sites across both periods. If a site is sampled twice, all of
      # its observations in both periods participate twice in the same draw.
      G <- nrow(counts);set.seed(20261202)
      w <- rmultinom(9999L,G,rep(1,G))
      draws <- crossprod(counts,w)
      ok <- draws["n1",]>0 & draws["n2",]>0
      if(any(ok)) {
        ci <- interval(100*(draws["k2",ok]/draws["n2",ok]-draws["k1",ok]/draws["n1",ok]))
        record$low_pp <- ci[1]; record$high_pp <- ci[2]
      }
      record$finite_draws <- sum(ok)
    } else record$reason <- "fewer than three informative sites in a comparison period"
    contrasts[[length(contrasts)+1L]] <- record
  }
}
write.csv(do.call(rbind,sources),file.path(output,"additional_source_support.csv"),row.names=FALSE,na="")
write.csv(do.call(rbind,contrasts),file.path(output,"additional_cluster_contrasts.csv"),row.names=FALSE,na="")
