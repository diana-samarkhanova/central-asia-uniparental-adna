# Open the RStudio project prepared by figures/reproduce.py.
if (!file.exists("data/source_lineages.csv")) {
  stop("Open the generated Central_Asia_Figures.Rproj and run source('make_figures.R').")
}
source("R/review.R", local=TRUE)
dir.create("figures",showWarnings=FALSE); dir.create("tables",showWarnings=FALSE)
read <- function(name) read.csv(file.path("data", paste0(name,".csv")),stringsAsFactors=FALSE,check.names=FALSE)
src <- read("source_lineages")
d <- prepare_records(read("central_asia_analysis_input_v1"), src)
d$region <- ifelse(d$country %in% c("Kazakhstan","Kyrgyzstan"),"KZ+KG","TJ+TM+UZ")
border <- read("ne110m_borders")
f <- read("period_frequencies"); named_ref <- read("named_lineage_frequencies")
pair <- subset(read("paired_male_contrasts"),
               region == "Kazakhstan_Kyrgyzstan" & period %in% c("B1_3", "B4_8") &
               mt_set == "mt_set" & y_set %in% c("y_with_q", "y_without_q"))
stopifnot(nrow(pair) == 4L, nrow(d) == nrow(src),
          !anyDuplicated(pair[c("period", "y_set")]))
# Verify the four point estimates against the marker calls. Use the same
# site-bootstrap intervals as Table 4, including the joint draw for the change.
planned <- subset(read("plan_tests"), cohort == "AADR" & kin == "all_pairs" & hypothesis == "H2" &
                    window %in% c("B1-3", "B4-8", "change") & definition %in% c("CDNOQ", "CDNO"))
stopifnot(nrow(planned) == 6L, !anyDuplicated(planned[c("window", "definition")]))
definition <- c(y_with_q = "CDNOQ", y_without_q = "CDNO")
for (i in seq_len(nrow(pair))) {
  p <- pair[i, ]
  a <- d[d$region == "KZ+KG" & if (p$period == "B1_3") d$b <= 3 else d$b >= 4, ]
  chk <- site_pair_summary(a, "mt_set", p$y_set, B = 0L, seed = 1L)
  ref <- planned[planned$window == sub("_", "-", p$period) &
                 planned$definition == definition[p$y_set], ]
  stopifnot(all(chk[c("n_men", "n_sites", "both", "mt_only", "y_only", "neither")] ==
                p[c("n_men", "n_sites", "both", "mt_only", "y_only", "neither")]),
            nrow(ref) == 1L, chk$n_men == ref$paired_men, chk$n_sites == ref$sites,
            isTRUE(all.equal(chk$y_minus_mt, p$y_minus_mt)),
            isTRUE(all.equal(chk$y_minus_mt, ref$estimate)))
  pair$cluster_ci_low[i] <- ref$ci_low
  pair$cluster_ci_high[i] <- ref$ci_high
}
for (key in names(definition)) {
  ref <- planned[planned$window == "change" & planned$definition == definition[key], ]
  early <- pair[pair$y_set == key & pair$period == "B1_3", ]
  late <- pair[pair$y_set == key & pair$period == "B4_8", ]
  stopifnot(nrow(ref) == 1L, early$n_men == ref$early_n, late$n_men == ref$late_n,
            isTRUE(all.equal(late$y_minus_mt - early$y_minus_mt, ref$estimate)))
  # A difference between windows has no single 2 x 2 table or denominator.
  change <- early
  change[vapply(change, is.numeric, logical(1))] <- NA_real_
  change$period <- "change"
  change$y_minus_mt <- ref$estimate
  change$cluster_ci_low <- ref$ci_low
  change$cluster_ci_high <- ref$ci_high
  pair <- rbind(pair, change)
}
stopifnot(all(is.finite(pair$cluster_ci_low)), all(is.finite(pair$cluster_ci_high)))
write.csv(pair, "tables/fig02_paired_contrasts.csv", row.names = FALSE, na = "")
null <- subset(read("adjacent_nulls"), subset=="all_calls" & design=="country_sampling_only")
div <- subset(read("standardized_diversity"),subset=="all_calls")
grid <- subset(read("specification_grid"),time_basis=="categorical period")
grid$df_benchmark <- grid$effect_df/(grid$effect_df+grid$residual_df)
grid$excess <- 100*(grid$partial_r2-grid$df_benchmark)
write.csv(grid,"tables/figS1_df_benchmark.csv",row.names=FALSE)
blue <- "#17647B"; orange <- "#AA4E26"; ink <- "#202A30"; faint <- "#D8DFE2"; muted <- "#56646B"
region_names <- c("KZ+KG","TJ+TM+UZ"); periods <- paste0("B",1:8)
period_titles <- calendar_period_titles()
keys <- c("mt_set","y_r1ab","U4","U5","U7","R1a","R1b","R2")
for(k in keys[-(1:2)]) d[[k]] <- named_lineage_membership(d, k)
# Percentile intervals propagate clustering while retaining participant weighting.
# Degenerate data do not identify sampling uncertainty. Keep their points and n.
RNGkind("Mersenne-Twister","Inversion","Rejection")
boot <- function(a,key) {
  value <- a[[key]]; ok <- !is.na(value); n <- sum(ok); k <- sum(value[ok])
  g <- as.integer(factor(a$site[ok])); G <- length(unique(g)); int <- c(NA_real_, NA_real_)
  if(G>=3L && k>0 && k<n) {
    counts <- tabulate(g,G); hits <- tabulate(g[value[ok]==1L],G)
    if (length(unique(hits/counts))>1L) int <- site_ratio_interval(hits, counts, draws=9999L)
  }
  data.frame(n=n,k=k,sites=G,p=if(n) k/n else NA,low=int[1],high=int[2])
}
set.seed(20261202)
dat <- do.call(rbind,lapply(region_names,function(reg) do.call(rbind,lapply(1:8,function(b)
  do.call(rbind,lapply(keys,function(key) cbind(region=reg,period=b,key=key,boot(d[d$region==reg & d$b==b,],key))))))))
write.csv(dat,"tables/lineage_estimates_and_intervals.csv",row.names=FALSE,na="")
for(b in 1:8) for(key in keys){
  a <- dat[dat$period==b & dat$key==key,]
  for(region in c("five_countries","Kazakhstan_Kyrgyzstan")){
    expected <- if(key %in% keys[1:2]){
      r <- f[f$region==region & f$period==periods[b] & f$marker_set==key,]; c(r$classifiable,r$set_members)
    }else{
      r <- named_ref[named_ref$region==region & named_ref$period==periods[b] & named_ref$lineage==key,]; c(r$classifiable,r$count)
    }
    u <- if(region=="five_countries") a else a[a$region=="KZ+KG",]
    stopifnot(length(expected)==2L,all(c(sum(u$n),sum(u$k))==expected))
  }
}
device <- function(file,width,height,draw){
  for(type in c("pdf","png","tif")){
    path <- file.path("figures",paste0(file,".",type))
    if(type=="pdf") cairo_pdf(path,width=width,height=height,family="Arial",pointsize=10)
    else if(type=="png") png(path,width=width,height=height,units="in",res=600,type="cairo",family="Arial",pointsize=10,bg="white")
    else tiff(path,width=width,height=height,units="in",res=600,type="cairo",family="Arial",pointsize=10,bg="white",compression="lzw")
    par(family="Arial",col=ink,col.axis=muted,col.lab=ink,fg=ink,las=1,mgp=c(2.2,.55,0),tcl=-.20)
    tryCatch(draw(),finally=dev.off())
  }
}
ygrid <- function(tick,labels=tick){abline(h=tick,col=faint,lwd=.7);axis(2,at=tick,labels=labels,lwd=0,lwd.ticks=.6,cex.axis=.88)}
mark <- function(a,x,color,symbol=21){
  ok <- !is.na(a$p); ci <- is.finite(a$low) & is.finite(a$high)
  segments(x[ci],100*a$low[ci],x[ci],100*a$high[ci],col=color,lwd=1.7)
  points(x[ok],100*a$p[ok],bg=ifelse(ci[ok],color,"white"),col=color,pch=symbol,cex=.94,lwd=1.15)
}
countrow <- function(z,axis_line,col,label){
  mtext(ifelse(z$n>0,z$n,"-"),side=1,at=1:8,line=axis_line,col=col,cex=.77)
  mtext(label,side=1,at=.4,line=axis_line,col=col,cex=.74,adj=1)
}
draw1 <- function(){
  par(mfrow=c(4,2),oma=c(2.0,.5,.6,.5),mar=c(.8,.6,1.8,.6))
  mapped <- is.finite(d$latitude_0_1deg) & is.finite(d$longitude_0_1deg)
  # DA56 is omitted from the map. Keep the AADR point for Eleke Sazy and flag its uncertain location.
  coord_status <- src$coordinate_status[match(d$project_record_id, src$project_record_id)]
  stopifnot(!anyNA(coord_status), !any(mapped & coord_status == "conflicting_locality"))
  eleke <- d$site_key == "SITE0024"
  stopifnot(any(eleke), all(mapped[eleke]), all(d$b[eleke]==4L),
            all(mapped == (coord_status != "conflicting_locality")))
  coord_status[eleke] <- "aadr_rounded_conflict"
  pts <- aggregate(list(individuals=rep(1,sum(mapped))),
    cbind(d[mapped,c("b","latitude_0_1deg","longitude_0_1deg")], coordinate_status=coord_status[mapped]),sum)
  write.csv(pts,"tables/mapped_site_period_coordinates.csv",row.names=FALSE)
  for(b in 1:8) {
    z <- pts[pts$b==b,]; n <- sum(d$b==b); miss <- n-sum(z$individuals)
    plot.new();plot.window(c(50,89),c(35.8,55.9),asp=1/cos(46*pi/180),xaxs="i",yaxs="i")
    for(r in unique(border$ring)){ h <- border[border$ring==r,]
      if(h$country[1] %in% unique(d$country)) polygon(h$lon,h$lat,col="#F1F3F2",border="#9DA8AA",lwd=.65)
    }
    for(r in unique(border$ring)){ h <- border[border$ring==r,]
      if(!h$country[1] %in% unique(d$country)) lines(h$lon,h$lat,col="#CAD0D1",lwd=.5)
    }
    z <- z[order(-z$individuals),]
    approximate <- z$coordinate_status=="approximate_from_locality"
    disputed <- z$coordinate_status=="aadr_rounded_conflict"
    regular <- !approximate & !disputed
    points(z$longitude_0_1deg[regular],z$latitude_0_1deg[regular],pch=21,
           bg=adjustcolor(blue,alpha.f=.77),col="white",lwd=.45,cex=.85*sqrt(z$individuals[regular]))
    if(any(approximate)) points(z$longitude_0_1deg[approximate],z$latitude_0_1deg[approximate],
           pch=23,bg="white",col=ink,lwd=1.1,cex=.85*sqrt(z$individuals[approximate]))
    if(any(disputed)) points(z$longitude_0_1deg[disputed],z$latitude_0_1deg[disputed],
           pch=22,bg="white",col=orange,lwd=1.55,cex=.85*sqrt(z$individuals[disputed]))
    mtext(paste0(periods[b],"    ",period_titles[b]),3,line=.30,adj=0,font=2,cex=.89)
    mtext(sprintf("%d mapped%s",n-miss,if(miss>0) paste0(", ",miss," unmapped") else ""),3,line=.30,adj=1,cex=.74,col=muted)
  }
  par(fig=c(0,1,0,.049),mar=rep(0,4),oma=rep(0,4),new=TRUE,cex=.66)
  plot.new();plot.window(c(0,1),c(0,1),xaxs="i",yaxs="i")
  text(.225,.50,"Individuals per location",adj=1,cex=1.19,col=muted)
  points(c(.247,.309,.377),rep(.5,3),pch=21,bg=adjustcolor(blue,alpha.f=.77),col="white",lwd=.45,cex=.85*sqrt(c(1,5,20)))
  text(c(.260,.329,.405),rep(.5,3),c("1","5","20"),adj=0,cex=1.19,col=muted)
  points(.482,.5,pch=23,bg="white",col=ink,cex=1.45,lwd=1.1)
  text(.500,.50,"Boz-Barmak (estimated)",adj=0,cex=1.14,col=muted)
  points(.736,.5,pch=22,bg="white",col=orange,cex=1.40,lwd=1.55)
  text(.753,.50,"Eleke Sazy (uncertain)",adj=0,cex=1.14,col=muted)
}
draw2 <- function(){
  layout(matrix(1:2,ncol=1), heights=c(1.23,1))
  par(mar=c(4.45,4.8,3.1,1.0), xaxs="i", yaxs="i")
  a <- subset(dat,region=="KZ+KG" & key=="mt_set")
  b <- subset(dat,region=="KZ+KG" & key=="y_r1ab")
  plot.new()
  plot.window(c(.47,8.53),c(-4,106))
  ygrid(seq(0,100,25))
  axis(1, at=1:8, labels=periods, lwd=0, lwd.ticks=.5, cex.axis=.92)
  mtext("A   Observed lineage frequencies by period",3,line=2.0,adj=0,font=2)
  mtext("Classifiable calls (%)",2,2.65,las=0)
  abline(v=3.5,col=muted,lty=3,lwd=.85)
  text(3.5,96.5,"900 BCE",pos=4,offset=.30,cex=.75,col=muted)
  legend("topleft",inset=c(0,-.135),xpd=NA,bty="n",horiz=TRUE,
         legend=c("mtDNA A/B/C/D/F/G/Y/Z","Y R1a or R1b"),pch=c(21,24),
         pt.bg=c(blue,orange),col=c(blue,orange),lty=1,lwd=1,cex=.88)
  x_mt <- 1:8 - .10
  x_y <- 1:8 + .10
  lines(x_mt,100*a$p,col=adjustcolor(blue,.65),lwd=1.1)
  lines(x_y,100*b$p,col=adjustcolor(orange,.65),lwd=1.1)
  mark(a,x_mt,blue,21)
  mark(b,x_y,orange,24)
  for (k in 1:2) {
    z <- if (k==1) a else b
    cc <- if (k==1) blue else orange
    mtext(paste(z$k,z$n,sep="/"),1,line=k+.62,at=1:8,col=cc,cex=.82)
    mtext(if (k==1) "mtDNA" else "Y",1,line=k+.62,at=.52,adj=1,col=cc,cex=.82)
  }
  par(mar=c(3.2,8.1,2.9,1))
  plot.new()
  plot.window(c(-70,40),c(.46,3.55))
  ticks <- seq(-60,40,20)
  abline(v=ticks,col=faint,lwd=.7)
  abline(v=0,col=muted,lty=2,lwd=.9)
  abline(h=1.5,col=faint,lwd=.75)
  mtext("B   Paired differences and change over time",3,line=1.95,at=-80.5,adj=0,font=2,xpd=NA)
  legend(x=-80.5,y=4.1,xpd=NA,bty="n",horiz=TRUE,
         legend=c("Y C/D/N/O/Q","Y C/D/N/O"),pch=c(21,22),pt.bg=c(ink,"white"),
         col=ink,cex=.87)
  axis(1, at=ticks,lwd=0,lwd.ticks=.5,cex.axis=.88)
  totals <- pair[match(c("B1_3", "B4_8"), pair$period), ]
  labels <- sprintf("%s\n%d men, %d sites",
                    c("3500\u2013901 BCE", "900 BCE\u20131500 CE"), totals$n_men, totals$n_sites)
  axis(2, at=c(3,2,1),labels=c(labels,"Change\nB4\u2013B8 minus B1\u2013B3"),
       lwd=0,tick=FALSE,line=-.15,cex.axis=.87)
  mtext("Y minus mtDNA (percentage points)",1,1.85,cex=.96)
  for (i in seq_len(nrow(pair))) {
    p <- pair[i,]
    incl_q <- p$y_set=="y_with_q"
    y <- match(p$period,c("change", "B4_8", "B1_3"))
    y <- y + if (incl_q) .17 else -.17
    lo <- 100*p$cluster_ci_low
    hi <- 100*p$cluster_ci_high
    segments(lo,y,hi,y,col=ink,lwd=1.45)
    points(100*p$y_minus_mt,y,pch=if (incl_q) 21 else 22,
           bg=if (incl_q) ink else "white",col=ink,cex=.98)
    text(hi+1.4,y,sprintf("%+.1f",100*p$y_minus_mt),adj=0,cex=.80)
  }
}
draw3 <- function(){
  par(mfrow=c(3,2),oma=c(.4,.65,2.0,.45),mar=c(4.05,3.65,1.65,.55),xaxs="i",yaxs="i")
  for(key in c("U4","R1a","U5","R1b","U7","R2")){
    a <- dat[dat$key==key & dat$region=="KZ+KG",]; b <- dat[dat$key==key & dat$region=="TJ+TM+UZ",]
    plot.new();plot.window(c(.38,8.55),c(-3,103));ygrid(c(0,25,50,75,100));axis(1,at=1:8,labels=periods,lwd=0,lwd.ticks=.5,cex.axis=.78)
    mtext(paste(if(startsWith(key,"U")) "mtDNA" else "Y",key),3,line=.4,adj=0,font=2)
    mark(a,1:8-.13,blue,21);mark(b,1:8+.13,orange,24)
    countrow(a,1.52,blue,"n1");countrow(b,2.49,orange,"n2")
  }
  mtext("Circles (n1): Kazakhstan + Kyrgyzstan",side=3,outer=TRUE,line=.7,at=.28,cex=.94,col=blue)
  mtext("Triangles (n2): Tajikistan + Turkmenistan + Uzbekistan",side=3,outer=TRUE,line=.7,at=.73,cex=.86,col=orange)
  mtext("Classifiable calls (%)",2,outer=TRUE,line=-.2,las=0,cex=.95)
}
draw4 <- function(){
  layout(matrix(1:2,2,1))
  par(mar=c(2.6,4.7,2.25,1.15),oma=c(.7,.3,.3,0),xaxs="i",yaxs="i")
  plot.new();plot.window(c(.35,7.65),c(-.015,1.015));ygrid(seq(0,1,.25));axis(1,at=1:7,labels=paste0("B",1:7,"-B",2:8),cex.axis=.87,lwd=0,lwd.ticks=.5)
  mtext("A   Adjacent periods",3,line=.65,adj=0,font=2);mtext("Total variation distance",2,3,las=0)
  legend("topright",inset=c(0,-.19),xpd=NA,bty="n",horiz=TRUE,legend=c("mtDNA","Y chromosome"),pch=c(16,17),col=c(blue,orange),cex=.82)
  for(marker in c("mtDNA","Y")){
    a <- null[null$marker==marker,]; idx <- match(a$early,periods) + if(marker=="Y").13 else -.13
    col <- if(marker=="Y")orange else blue; sh <- if(marker=="Y")17 else 16
    segments(idx,a$reference_q025,idx,a$reference_q975,col=adjustcolor(col,alpha.f=.55),lwd=2)
    segments(idx-.065,a$null_mean,idx+.065,a$null_mean,col=ink,lwd=1.25)
    points(idx,a$statistic_tv,col=col,pch=sh,cex=1.06)
  }
  par(mar=c(2.5,4.7,2.1,1.15))
  plot.new();plot.window(c(.35,8.65),c(.85,6.15));ygrid(1:6);axis(1,at=1:8,labels=periods,lwd=0,lwd.ticks=.5)
  mtext("B   Diversity at six sampled sites",3,line=.55,adj=0,font=2);mtext("Effective number of lineages",2,3,las=0)
  for(marker in c("mtDNA","Y")){
    a <- div[div$marker==marker,];idx <- match(a$period,periods) + if(marker=="Y") .13 else -.13
    col <- if(marker=="Y")orange else blue; sh <- if(marker=="Y")17 else 16
    segments(idx,a$hill1_draw_q025,idx,a$hill1_draw_q975,lwd=1.9,col=adjustcolor(col,alpha.f=.58))
    points(idx,a$mean_rarefied_hill1,pch=sh,col=col,cex=1.04)
  }
}
drawS1 <- function(){
  sc <- c("baseline","direct_dates_only",sprintf("STUDY%03d",1:15))
  labels <- c("All individuals","Directly dated","Akbari 2026","Allentoft 2015","Allentoft 2024","Damgaard 2018 (Nature)","Damgaard 2018 (Science)","Gnecchi-Ruscone 2025","Gnecchi-Ruscone 2021","Guarino-Vignon 2022","J\u00e4rve 2019","Kumar 2021","Lazaridis 2025","Narasimhan 2019","Rymbekova 2025 (preprint)","Spyrou 2022","Unterl\u00e4nder 2017")
  grid$id <- ifelse(grid$scenario=="leave_one_publication_out",grid$omitted_study,grid$scenario)
  par(mfrow=c(1,2),mar=c(3.2,9.5,2.4,.55),oma=c(1.2,.1,1.8,.35),xaxs="i",yaxs="i")
  limits <- range(c(0,grid$excess),finite=TRUE)+c(-1,1)
  for(marker in c("mtDNA","Y")){
    if(marker=="Y")par(mar=c(3.2,.75,2.4,.55))
    plot.new();plot.window(limits,c(.4,17.6));abline(h=1:17,col=faint,lwd=.6);abline(v=0,lty=2,lwd=.9,col=muted)
    axis(1,cex.axis=.85,lwd=0,lwd.ticks=.6)
    if(marker=="mtDNA") axis(2,at=17:1,labels=labels,lwd=0,tick=FALSE,cex.axis=.73,line=-.05)
    mtext(if(marker=="Y") "Y chromosome" else marker,3,line=.5,adj=0,font=2)
    for(h in 1:3){
      a <- grid[grid$marker==marker & grid$minimum_calls==h,]
      y <- 18-match(a$id,sc)+(2-h)*.19
      points(a$excess,y,cex=.72,pch=c(16,17,15)[h],col=c(blue,orange,"#625588")[h])
    }
  }
  mtext("Partial R-squared minus degrees-of-freedom benchmark (percentage points)",1,outer=TRUE,cex=.94,line=.05)
  mtext("Circles: 1+ call",3,outer=TRUE,at=.24,cex=.94,line=.2,col=blue)
  mtext("Triangles: 2+ calls",3,outer=TRUE,at=.50,cex=.94,line=.2,col=orange)
  mtext("Squares: 3+ calls",3,outer=TRUE,at=.75,cex=.94,line=.2,col="#625588")
}
device("fig01",8.1,7.15,draw1)
device("fig02",7.4,6.5,draw2)
device("fig03",7.8,7.35,draw3)
device("figS2",7.4,5.65,draw4)
device("figS1",8.45,6.25,drawS1)
message("Generated Figures 1-3, S1 and S2. Plot data are in data/ and tables/.")

