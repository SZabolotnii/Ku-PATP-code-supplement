read <- function(name) read.csv(paste0("results/",name,".csv"))
r <- read("calibration_risk")
p <- read("calibration_pairs")
d <- read("calibration_diagnostics")
t3 <- read("t3_control")
t5 <- read("midpoint")
stopifnot(nrow(r)==280,nrow(p)==175,nrow(d)==35,nrow(t3)==5,nrow(t5)==25,
          sum(d$count)==2440000,sum(d$fallback)==0, round(max(d$maximum))==10449,
          max(abs(t3$difference))<.0016,all(is.finite(r$relative)),all(p$mcse>=0))
risk <- function(method,law,n) r$relative[r$law==law & r$N==n & r$method==method]
for (i in seq_len(nrow(p))) {
  pair <- p$contrast[i]
  a <- if(pair=="weights") "fixed" else "adaptive"
  b <- switch(pair,weights="oracle",selection="fixed",pair)
  delta <- risk(a,p$law[i],p$N[i])-risk(b,p$law[i],p$N[i])
  stopifnot(abs(delta-p$delta[i])<1e-10)
}
check <- function(law,n,contrast,value,se) {
  z <- p[p$law==law & p$N==n & p$contrast==contrast,]
  stopifnot(nrow(z)==1,round(z$delta,4)==value,round(z$mcse,4)==se)
}
check("GG(4)",100,"selection",.0661,.0082)
check("GG(4)",100,"weights",.0200,.0037)
check("Laplace",100,"selection",-.0006,.0047)
check("Laplace",100,"weights",.0422,.0052)
check("GG(4)",1000,"selection",.0152,.0031)
check("Laplace",1000,"selection",.0118,.0012)
stopifnot(all(round(t3$outside*100,2)==c(26.16,19.25,9.80,1.03,.04)),
          all(round(t3$difference[c(1,3)],5)==c(.00158,-.00054)),
          all(round(t3$paired_mcse[c(1,3)],5)==c(.00120,.00013)))
z <- subset(t5,method=="log" & N %in% c(100,1000))
stopifnot(all(round(z$paired,5)==c(-.00421,-.00021)),
          all(round(z$paired_se,5)==c(.00078,.00051)),
          round(z$median_cond[1],2)==7.93,
          round(subset(t5,method=="grid" & N==100)$median_cond)==2217)
rows <- vapply(unique(r$law), function(law){
  z <- subset(p,contrast=="selection" & N==100)
  z <- z[z$law==law,]
  x <- vapply(c("low","high","oracle","fixed","adaptive"),risk,0,law=law,n=100)
  paste(c(law,sprintf("%.3f",x),sprintf("$%+.4f$ (%.4f) \\\\",z$delta,z$mcse)),collapse=" & ")
},"")
writeLines(rows,"../tables/calibration.tex")
cat("PASS: 35 designs, 280 risks, 175 paired contrasts, t3, t5 and diagnostics\n")
