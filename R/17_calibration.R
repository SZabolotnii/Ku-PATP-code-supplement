# Run from R/. Each training sample and test sample has n observations.
source("design.R")
reference <- read.csv("results/robust_asymptotic.csv")
sizes <- c(50,100,200,500,1000)
cells <- expand.grid(index=seq_along(laws),n=sizes)
reps <- 4000L
fit <- function(x, allowed) {
  r <- x-mean(x)
  a <- abs(r)
  powers <- exp(outer(log(a),pg[allowed]))
  v <- mean(r^2)
  w <- colMeans(powers^2)-colMeans(sign(r)*powers)^2
  u <- colMeans(powers*a)
  b <- pg[allowed]*colMeans(powers/a)
  rho <- abs(u)/sqrt(v*w)
  condition <- (1+rho)/(1-rho)
  delta <- v*w-u^2
  gap <- v*b-u
  criterion <- delta/(delta+gap^2)
  bad <- !is.finite(condition) | condition>1e10 | !is.finite(criterion)
  criterion[bad] <- 1
  weight <- v*gap/(delta+gap^2)
  weight[bad] <- 0
  list(k=weight, condition=condition, bad=bad, pick=which.min(criterion))
}
cell <- function(i) {
  set.seed(20270101L+i)
  law <- names(laws)[cells$index[i]]
  L <- laws[[law]]
  n <- cells$n[i]
  allowed <- which(vapply(pg,function(p) finite_ok(law,p),logical(1)))
  star <- match(reference$alpha_star[reference$law==law],grid[allowed])
  p <- pg[allowed][star]
  nu <- nu_of(L)
  gap <- L$c2*p*nu(p-1)-nu(p+1)
  known <- L$c2*gap/(L$c2*nu(2*p)-nu(p+1)^2+gap^2)
  coefficient <- function(F,b) {
    h <- solve(F,b)
    h[2]/sum(h*b)
  }
  F <- matrix(c(L$c2,nu(p+1),nu(p+1),nu(2*p)),2)
  stopifnot(abs(known-coefficient(F,c(1,p*nu(p-1))))<1e-8)
  trial <- function(check) {
    training <- L$r(n)
    f <- fit(training,allowed)
    if (check) {
      ref <- build_F2_b_hstar(training,mean(training),pg[allowed[f$pick]])
      stopifnot(abs(f$k[f$pick]-coefficient(ref$F2,ref$b))<1e-7)
    }
    ids <- c(1,length(allowed),star,f$pick)
    x <- L$r(n)
    m <- mean(x)
    r <- x-m
    scores <- colMeans(sign(r)*exp(outer(log(abs(r)),pg[allowed[ids]])))
    patp <- m+f$k[ids]*scores
    c(mean=m,median=median(x),Huber=huber_loc(x),low=patp[1],high=patp[2],
      oracle=m+known*scores[3],fixed=patp[3],adaptive=patp[4],
      selected=grid[allowed[f$pick]],condition=f$condition[f$pick],
      worst=max(f$condition),fallback=sum(f$bad))
  }
  z <- t(sapply(seq_len(reps),function(j) trial(j<=20)))
  errors <- z[,1:8]
  risk <- errors^2*n/L$c2
  stopifnot(all(is.finite(risk)))
  se <- function(x) sd(x)/sqrt(length(x))
  stats <- data.frame(law,N=n,method=colnames(errors),bias=colMeans(errors),
                      bias_se=apply(errors,2,se),mse=colMeans(errors^2),
                      relative=colMeans(risk),mcse=apply(risk,2,se))
  differences <- cbind(weights=risk[,"fixed"]-risk[,"oracle"],
                       selection=risk[,"adaptive"]-risk[,"fixed"],
                       low=risk[,"adaptive"]-risk[,"low"],
                       high=risk[,"adaptive"]-risk[,"high"],
                       Huber=risk[,"adaptive"]-risk[,"Huber"])
  contrasts <- data.frame(law,N=n,contrast=colnames(differences),
                          delta=colMeans(differences),mcse=apply(differences,2,se))
  diagnostics <- data.frame(law,N=n,reps,alpha=grid[allowed[star]],upper=max(grid[allowed]),
      median_cond=median(z[,"condition"]),p99=quantile(z[,"condition"],.99),
      maximum=max(z[,"worst"]),fallback=sum(z[,"fallback"]),
      count=reps*length(allowed),hit=mean(z[,"selected"]==grid[allowed[star]]))
  list(stats,contrasts,diagnostics)
}
out <- parallel::mclapply(seq_len(nrow(cells)),cell,mc.cores=5)
stopifnot(all(vapply(out,is.list,logical(1))))
for (j in 1:3) {
  result <- do.call(rbind,lapply(out,"[[",j))
  write.csv(result,paste0("results/calibration_",c("risk","pairs","diagnostics")[j],".csv"),row.names=FALSE)
}
