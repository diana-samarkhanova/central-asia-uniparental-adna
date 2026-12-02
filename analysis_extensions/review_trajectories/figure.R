# Draw the review figure directly from the aggregate CSVs. All SVG labels remain text.
draw_trajectories <- function(directory) {
  freq <- read.csv(file.path(directory,"period_frequencies.csv"))
  pairs <- read.csv(file.path(directory,"paired_male_contrasts.csv"))
  a <- subset(freq,region=="Kazakhstan_Kyrgyzstan" & period %in% paste0("B",1:8))
  mt <- subset(a,marker_set=="mt_set"); y <- subset(a,marker_set=="y_r1ab")
  mt <- mt[match(paste0("B",1:8),mt$period),]
  y <- y[match(paste0("B",1:8),y$period),]
  p <- subset(pairs,region=="Kazakhstan_Kyrgyzstan" & period=="B4_8" & mt_set=="mt_set" & y_set=="y_with_q")
  stopifnot(nrow(p)==1L,nrow(mt)==8L,nrow(y)==8L,all(mt$source_basis=="source_recovered"))
  ink <- "#172C3D"; grey <- "#48606A"; grid <- "#DCE5E7"; mtcol <- "#167A73"
  ycol <- "#A04B36"; y2col <- "#55547D"
  elements <- character()
  emit <- function(...) elements <<- c(elements,sprintf(...))
  txt <- function(x,y,label,size=14,color=ink,anchor="start",weight="normal") {
    emit('<text x="%.1f" y="%.1f" font-size="%s" fill="%s" text-anchor="%s" font-weight="%s">%s</text>',
         x,y,size,color,anchor,weight,label)
  }
  line <- function(x,y,X,Y,col=grid,width=1,dash="") {
    emit('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="%.1f" stroke-dasharray="%s"/>',
         x,y,X,Y,col,width,if(nzchar(dash)) dash else "none")
  }
  dot <- function(x,y,col,r=4) emit('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="%s"/>',x,y,r,col)
  tri <- function(x,y,col) emit('<path d="M %.1f %.1f l 5 8.5 h -10 z" fill="%s"/>',x,y-5,col)
  emit('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 940 464" role="img" aria-labelledby="title desc">')
  emit('<title id="title">Lineage frequencies in published individuals from Kazakhstan and Kyrgyzstan</title>')
  emit('<desc id="desc">Panel A shows eight period frequencies with denominators. Panel B compares two marker sets within men with both classifiable calls. The paired interval resamples archaeological sites.</desc>')
  emit('<rect width="940" height="464" fill="#fff"/><g font-family="Arial,Helvetica,sans-serif">')
  txt(18,28,"a",18,weight="bold"); txt(42,28,"Lineages by period in Kazakhstan and Kyrgyzstan",18,weight="bold")
  txt(570,28,"b",18,weight="bold"); txt(594,28,"Two markers in the same men",18,weight="bold")
  dot(44,54,mtcol); txt(55,59,"mtDNA: A, B, C, D, F, G, Y, Z",13)
  tri(285,54,ycol); txt(297,59,"Y: R1a or R1b",13)
  x <- seq(82,513,length.out=8); yy <- function(p) 281-174*p
  for(k in seq(0,1,.25)){
    line(67,yy(k),523,yy(k));txt(60,yy(k)+4,paste0(100*k,"%"),12,grey,"end")
  }
  for(i in seq_along(x)) {
    txt(x[i],307,mt$period[i],12,anchor="middle")
    if (i>1L) {
      if(all(is.finite(mt$frequency[c(i-1,i)]))) line(x[i-1],yy(mt$frequency[i-1]),x[i],yy(mt$frequency[i]),mtcol,2)
      if(all(is.finite(y$frequency[c(i-1,i)]))) line(x[i-1],yy(y$frequency[i-1]),x[i],yy(y$frequency[i]),ycol,2)
    }
  }
  for(i in seq_along(x)) {
    if(is.finite(mt$frequency[i])) dot(x[i],yy(mt$frequency[i]),mtcol,4.4)
    if(is.finite(y$frequency[i])) tri(x[i],yy(y$frequency[i]),ycol)
    txt(x[i],334,mt$classifiable[i],12,mtcol,"middle")
    txt(x[i],354,y$classifiable[i],12,ycol,"middle")
  }
  txt(12,334,"mt n",12,mtcol);txt(12,354,"Y n",12,ycol)
  line(548,13,548,367)
  txt(570,61,sprintf("B4&#8211;B8: %d men, %d sites",p$n_men,p$n_sites),14,grey)
  counts <- c(p$both+p$mt_only,p$both+p$y_only)
  for(i in 1:2){
    cy <- c(104,159)[i]; v <- c(p$mt_fraction,p$y_fraction)[i]
    col <- c(mtcol,y2col)[i]
    txt(570,cy,c("mtDNA: A, B, C, D, F, G, Y, Z","Y: C, D, N, O, Q")[i],14,col)
    txt(919,cy,sprintf("%d/%d  (%.1f%%)",counts[i],p$n_men,100*v),14,ink,"end","bold")
    line(570,cy+12,919,cy+12,grid,5);line(570,cy+12,570+349*v,cy+12,col,5)
  }
  txt(570,213,"Paired difference (Y minus mtDNA)",14,weight="bold")
  txt(570,242,sprintf("%.1f percentage points",100*p$y_minus_mt),17,y2col,weight="bold")
  txt(570,264,sprintf("Site-bootstrap 95%% CI: %.1f to %.1f",100*p$cluster_ci_low,100*p$cluster_ci_high),14,grey)
  dx <- function(v) 585+(v+.50)/.60*320
  line(dx(-.50),298,dx(.10),298,grid,1.3);line(dx(0),280,dx(0),310,grey,1,"3 3")
  line(dx(p$cluster_ci_low),298,dx(p$cluster_ci_high),298,y2col,2.6)
  for(v in c(p$cluster_ci_low,p$cluster_ci_high)) line(dx(v),291,dx(v),305,y2col,1.8)
  dot(dx(p$y_minus_mt),298,y2col,4.4)
  for(v in c(-.50,-.25,0,.10))txt(dx(v),329,if(v==0) "0" else sprintf("%+.0f",100*v),12,grey,"middle")
  txt(744,350,"Percentage points",12,grey,"middle")
  line(17,378,923,378)
  txt(18,402,"B1 3500&#8211;2501 BCE   &#183;   B2 2500&#8211;1801 BCE   &#183;   B3 1800&#8211;901 BCE   &#183;   B4 900&#8211;201 BCE",13,grey)
  txt(18,424,"B5 200 BCE&#8211;300 CE   &#183;   B6 301&#8211;650 CE   &#183;   B7 651&#8211;1000 CE   &#183;   B8 1001&#8211;1500 CE",13,grey)
  txt(18,450,"n = classifiable calls. Lines connect observed period proportions. The Y lineage sets differ between panels.",13,grey)
  emit('</g></svg>')
  writeLines(enc2utf8(elements),file.path(directory,"lineage_trajectories.svg"),useBytes=TRUE)
}
if (sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L)
  draw_trajectories(args[1])
}
