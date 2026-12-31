library(SA26204141)
set.seed(17)
for (m in 1:4) {
  grid <- as.matrix(expand.grid(rep(list(1:5), m)))
  keep <- apply(grid, 1, function(r) all(diff(r)>=0))
  for (i in 1:12) {
    D <- matrix(sample(-3:4,5*m,TRUE),5,m)
    ref <- max(apply(grid[keep,,drop=FALSE],1,function(idx)
      mean(D[cbind(idx,seq_len(m))])))
    z <- ordered_path_cpp(D)
    stopifnot(z$value==ref, all(diff(z$index)>=0),
              mean(D[cbind(z$index,seq_len(m))])==ref)
  }
}
stopifnot(youden_empirical(list(1:3,4:6))$J==1,
          youden_empirical(list(1:3,1:3))$J==0,
          all(ordered_path_cpp(matrix(0,4,2))$index==1L))
for (bad in list(list(1:3),list(NA,2),list(1,Inf),list(numeric(),1)))
  stopifnot(inherits(try(youden_empirical(bad),silent=TRUE),"try-error"))
for (k in 2:4) {
  s <- lapply(seq_len(k),function(i) exp(qnorm(ppoints(95))+i-1))
  z <- youden_drm(s, c(-.5,.5), 9L)
  stopifnot(z$regular, abs(z$kappa)<.02, abs(z$J-(2*pnorm(.5)-1))<.01,
            max(abs(log(z$cuts)-(seq_len(k-1)-.5)))<.03,
            abs(sum(z$correct)-1-(k-1)*z$J)<1e-8, z$mass_error<1e-7,
            min(eigen(z$covariance,symmetric=TRUE)$values)> -1e-9)
}
z <- youden_drm(s,c(.1,.3),5L)
stopifnot(!z$regular,all(is.na(z$ci)))
set.seed(41)
a <- gibbs_cpp(30L,7L,2,3,.5)
set.seed(41)
b <- matrix(0,30,2)
y <- .5
for(i in 1:30) {
  x <- rbinom(1,7,y)
  y <- rbeta(1,x+2,7-x+3)
  b[i,] <- c(x,y)
}
stopifnot(identical(a,b))
set.seed(4141)
s <- lapply(c(0,2,1,3),function(m) rlnorm(60,m))
z <- youden_drm(s,grid_size=7L)
stopifnot(anyDuplicated(z$cuts)>0, !z$regular, all(is.na(z$ci)),
          grepl("merged_cutpoints",z$reason))
