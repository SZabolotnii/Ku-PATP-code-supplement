source("design.R")
moment5 <- function(q) 5^(q/2)*beta((1+q)/2,(5-q)/2)/beta(0.5,2.5)
ratio <- vapply(pg,function(p) g2_of(moment5,p),0)
limit <- 1/(1+1/(9*(pi^2/4-2)))
stopifnot(grid[which.min(ratio)]==0.45,abs(min(ratio)-0.808306517823)<1e-10,
          abs(limit-0.807936446414)<1e-10)
# Columns correspond to the raw collision, its divided difference, and the best grid point.
p <- pg[which.min(ratio)]
run <- function(n) {
  set.seed(20270800+n)
  trial <- function() {
    x <- rt(n,5)
    r <- x-mean(x)
    y <- rt(n,5)
    e <- y-mean(y)
    stopifnot(qr(cbind(r,r))$rank==1)
    estimate <- function(z,b,test) {
      F <- cov(cbind(r,z))*(n-1)/n
      k <- kappa(cov2cor(F),exact=TRUE)
      h <- solve(F,c(1,b))
      c(mean(y)+h[2]*mean(test)/sum(h*c(1,b)),k)
    }
    logfit <- estimate(r*log(abs(r)),mean(1+log(abs(r))),e*log(abs(e)))
    power <- estimate(sign(r)*abs(r)^p,p*mean(abs(r)^(p-1)),sign(e)*abs(e)^p)
    c(mean(y),median(y),huber_loc(y),logfit[1],power[1],logfit[2],power[2])
  }
  z <- t(replicate(4000,trial()))
  losses <- n*z[,1:5]^2/(5/3)
  difference <- losses[,4]-losses[,5]
  data.frame(N=n,method=c("mean","median","Huber","log","grid"),bias=colMeans(z[,1:5]),
             relative=colMeans(losses),mcse=apply(losses,2,sd)/sqrt(nrow(z)),
             paired=mean(difference),paired_se=sd(difference)/sqrt(nrow(z)),
             median_cond=c(NA,NA,NA,median(z[,6]),median(z[,7])))
}
results <- do.call(rbind,lapply(c(50,100,200,500,1000),run))
write.csv(results,"results/midpoint.csv",row.names=FALSE)
print(c(grid=min(ratio),limit=limit))
