## ----setup, include=FALSE-----------------------------------------------------
library(SA26204141)
knitr::opts_chunk$set(error=FALSE,fig.width=7,fig.height=4.4,dpi=110,fig.align="center")
options(digits=7)
set.seed(4141)

## ----sample-------------------------------------------------------------------
set.seed(4141)
s <- lapply(0:2, function(mu) rlnorm(160, mu))
emp <- youden_empirical(s)
fit <- youden_drm(s)
truth <- c(J=2*pnorm(.5)-1, c1=exp(.5), c2=exp(1.5))
res <- rbind(Truth=truth, Empirical=c(emp$J, emp$cuts),
             DRM=c(fit$J, fit$cuts))
knitr::kable(res, digits=4, caption="同一份样本上的估计与总体真值")
stopifnot(abs(sum(fit$correct)-1-2*fit$J) < 1e-7)

## ----distribution, echo=FALSE, fig.cap="图 1　横轴为原始读数的对数。实线为理论密度，虚线标出模型估计的切点，点线标出真切点。"----
x <- seq(-3,5,length.out=401)
cols <- c("#12577A","#138477","#C26032")
matplot(x, sapply(0:2, function(m) dnorm(x,m)), type="l",lty=1,
        lwd=3,col=cols,xlab="log(marker)",ylab="Density",bty="l")
abline(v=c(.5,1.5),lty=3,col="grey40",lwd=2)
abline(v=log(fit$cuts),lty=2,col="#172D42",lwd=2)
legend("topright",paste("Class",1:3),lty=1,lwd=3,col=cols,bty="n")

## ----counterexample-----------------------------------------------------------
d <- cbind(c(0,.1,.6,0), c(0,.7,.1,0))
apply(d,2,which.max)
ordered_path_cpp(d)

## ----validate-----------------------------------------------------------------
brute <- function(d) {
  a <- as.matrix(expand.grid(rep(list(seq_len(nrow(d))),ncol(d))))
  a <- a[apply(a,1,function(z) all(diff(z)>=0)),,drop=FALSE]
  max(apply(a,1,function(z) mean(d[cbind(z,seq_len(ncol(d)))])))
}
set.seed(88)
D <- matrix(runif(24),8,3)
stopifnot(isTRUE(all.equal(brute(D),ordered_path_cpp(D)$value)))
bench <- microbenchmark::microbenchmark(
  Enumeration=brute(D), Compiled=ordered_path_cpp(D), times=20L)
knitr::kable(summary(bench,unit="us")[,c("expr","lq","median","uq")],
             digits=2,caption="路径优化耗时（微秒），两列分位数为四分位点")

## ----profile, fig.cap="图 2　剖面对数似然相对于最大值的变化。竖虚线标出估计的变换参数。"---------------------
pr <- subset(fit$profile, is.finite(loglik))
plot(pr$kappa,pr$loglik-max(pr$loglik),type="b",pch=16,
     xlab=expression(kappa),ylab="Relative log likelihood",
     bty="l",col="#176879")
abline(v=fit$kappa,lty=2,col="#BA522B",lwd=2)
c(kappa=fit$kappa, total_mass_error=fit$mass_error)

## ----intervals----------------------------------------------------------------
fit$reason
id <- c("J","c1","c2","P1","P2","P3")
knitr::kable(cbind(estimate=fit$estimates,SE=fit$se,fit$ci)[id,],
             digits=4,caption="指数、切点和各组正确率的逐项 95% 区间")

## ----boundary-----------------------------------------------------------------
restricted <- youden_drm(s, bounds=c(.1,.3), grid_size=7L)
restricted$reason
restricted$ci["J",]

## ----simulation---------------------------------------------------------------
sim <- read.csv(system.file("extdata","paired.csv",package="SA26204141"))
errors <- lapply(split(sim,sim$method), function(z) {
  err <- sweep(as.matrix(z[,names(truth)]),2,truth,"-")
  c(fits=sum(complete.cases(err)), bias_J=mean(err[,1]),
    sqrt(colMeans(err^2)))
})
knitr::kable(do.call(rbind,errors), digits=4,
  col.names=c("成功次数","J 偏差","J RMSE","第一刀 RMSE","第二刀 RMSE"))
ok <- subset(sim,method=="DRM" & regular)
cover <- mean(ok$lower <= truth[1] & ok$upper >= truth[1])
c(intervals=nrow(ok),coverage=cover,MCSE=sqrt(cover*(1-cover)/nrow(ok)))

## ----paired, echo=FALSE, fig.cap="图 3　每点对应同一批样本。对角线下方表示 DRM 对指数的绝对误差较小。"------
a <- abs(subset(sim,method=="ECDF")$J-truth[1])
b <- abs(subset(sim,method=="DRM")$J-truth[1])
lim <- c(0,max(a,b)*1.05)
plot(a,b,pch=19,col=ifelse(a>b,"#15807799","#C5653499"),
     xlim=lim,ylim=lim,xlab="Absolute error | ECDF",ylab="Absolute error | DRM",
     bty="l",asp=1)
abline(0,1,lty=2,lwd=2,col="#425566")

## ----reproduce, eval=FALSE----------------------------------------------------
# source(system.file("examples","compare.R",package="SA26204141"))

## ----flowers------------------------------------------------------------------
flowers <- split(datasets::iris$Sepal.Length, datasets::iris$Species)
e <- youden_empirical(flowers)
f <- youden_drm(flowers)
knitr::kable(rbind(ECDF=c(e$J,e$cuts,e$correct),
                   DRM=c(f$J,f$cuts,f$correct)), digits=3,
             col.names=c("J","c1","c2",names(flowers)))
f$kappa
f$reason

