# Rebuild the paired experiment in a writable directory.
library(SA26204141)
set.seed(20264141)
trial <- function(i) {
  s <- lapply(0:2,function(mu) rlnorm(80,mu))
  emp <- youden_empirical(s)
  fit <- tryCatch(youden_drm(s, grid_size=9L),error=function(e) NULL)
  row <- function(method,z) {
    v <- if (is.null(z)) rep(NA_real_,3) else c(z$J,z$cuts)
    data.frame(trial=i,method=method,J=v[1],c1=v[2],c2=v[3],
      regular=if(method=="ECDF") NA else isTRUE(z$regular),
      lower=if(isTRUE(z$regular)) z$ci["J",1] else NA_real_,
      upper=if(isTRUE(z$regular)) z$ci["J",2] else NA_real_)
  }
  rbind(row("ECDF",emp),row("DRM",fit))
}
sim <- do.call(rbind,lapply(1:100,trial))
write.csv(sim,"paired.csv",row.names=FALSE)
