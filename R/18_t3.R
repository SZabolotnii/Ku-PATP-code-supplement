source("design.R")
valid <- 2*pg < 3
trial <- function(n) {
  x <- rt(n,3)
  g <- plug_in(x)
  full <- grid[which.min(g)]
  restricted <- grid[valid][which.min(g[valid])]
  loss <- function(a) n*patp_full(x,a,mu_init=mean(x),max_iter=10)^2/3
  orig <- loss(full)
  alt <- if(full==restricted) orig else loss(restricted)
  c(full>0.75,orig,alt,alt-orig)
}
sizes <- c(50,100,200,500,1000)
stored <- subset(read.csv("results/robust_monte_carlo.csv"),law=="Student-t(3)")
out <- parallel::mclapply(seq_along(sizes),function(i){
  z <- do.call(cbind,lapply(1:8,function(j){
    set.seed(20261227L+7000L+100L*i+j)
    replicate(2000,trial(sizes[i]))
  }))
  stopifnot(abs(mean(z[2,])-stored$patp_adaptive[stored$N==sizes[i]])<0.000051)
  c(sizes[i],rowMeans(z),sd(z[4,])/sqrt(ncol(z)))
},mc.cores=5)
stopifnot(all(vapply(out,is.numeric,logical(1))))
results <- do.call(rbind,out)
colnames(results) <- c("N","outside","full","restricted","difference","paired_mcse")
write.csv(results,"results/t3_control.csv",row.names=FALSE)
