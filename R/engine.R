drm_softmax <- function(A) {
  A <- A-apply(A,1L,max)
  E <- exp(A); E/rowSums(E)
}

drm_logit <- function(par,Z,y,K,hessian=FALSE) {
  n <- nrow(Z); p <- ncol(Z)
  eta <- cbind(0,Z%*%matrix(par,p,K-1L)); mx <- apply(eta,1L,max)
  P <- drm_softmax(eta)
  score <- as.vector(crossprod(Z,sapply(2:K,function(k) as.numeric(y==k)-P[,k])))/n
  ans <- list(ll=mean(eta[cbind(seq_len(n),y)]-mx-log(rowSums(exp(eta-mx)))),
              score=score,P=P)
  if(hessian) {
    H <- matrix(0,p*(K-1L),p*(K-1L))
    ix <- function(k) ((k-2L)*p+1L):((k-1L)*p)
    for(k in 2:K) for(l in 2:K)
      H[ix(k),ix(l)] <- crossprod(Z,Z*(P[,k]*(as.numeric(k==l)-P[,l])))/n
    ans$H <- H
  }
  ans
}

drm_cdf <- function(fit,at) {
  index <- findInterval(at,fit$sorted_x)
  t(fit$cdf_cumulative[index+1L,,drop=FALSE])
}

# Dynamic programming over all finite, strictly complementary KKT blocks.
# A node a:b skips intervening classes and uses a positive a/(b+1) crossing.
# This resolves empirical-CDF plateaus using actual stationary boundaries.
drm_regular_root_path <- function(fit,pair_roots,tolerance=1e-8) {
  K<-fit$K;m<-K-1L;theta<-fit$theta;basis<-fit$basis
  nodes<-list();ending<-vector('list',m)
  for(b in seq_len(m))for(a in seq_len(b)) {
    rr<-pair_roots[[a+(b)*K]]
    if(!length(rr))next
    delta<-theta[,b+1L]-theta[,a]
    rr<-rr[as.vector(basis$derivative(rr)%*%delta[-1L])>1e-10]
    for(t in rr) {
      if(b>a) {
        margin<-as.vector(c(1,basis$feature(t))%*%
                   (theta[,a]-theta[,(a+1L):b,drop=FALSE]))
        if(any(margin<=tolerance))next
      }
      previous<-NA_integer_;prefix<-0
      if(a>1L) {
        available<-ending[[a-1L]]
        if(!length(available))next
        available<-available[vapply(nodes[available],function(z)z$t<t-tolerance,logical(1))]
        if(!length(available))next
        previous<-available[which.max(vapply(nodes[available],`[[`,numeric(1),'value'))]
        prefix<-nodes[[previous]]$value
      }
      F<-drm_cdf(fit,t)[,1L]
      j<-length(nodes)+1L
      nodes[[j]]<-list(a=a,b=b,t=t,value=prefix+(F[a]-F[b+1L])/m,previous=previous)
      ending[[b]]<-c(ending[[b]],j)
    }
  }
  if(!length(ending[[m]]))return(NULL)
  last<-ending[[m]][which.max(vapply(nodes[ending[[m]]],`[[`,numeric(1),'value'))]
  best<-nodes[[last]]$value;cuts<-rep(NA_real_,m)
  repeat {
    node<-nodes[[last]];cuts[node$a:node$b]<-node$t
    if(is.na(node$previous))break
    last<-node$previous
  }
  list(cuts=cuts,value=best)
}

drm_thresholds <- function(fit) {
  K <- fit$K; m <- K-1L; x <- fit$x; theta <- fit$theta; b <- fit$basis
  grid <- c(-Inf,sort(unique(x)),Inf)
  F <- drm_cdf(fit,grid)
  D <- t(F[1:m,,drop=FALSE]-F[2:K,,drop=FALSE])
  global <- ordered_path_cpp(D)
  roots <- vector("list",m); all_roots <- numeric();pair_roots<-vector('list',K*K)
  for(k in 1:(K-1L)) for(l in (k+1L):K) {
    delta <- theta[,l]-theta[,k]
    rr <- b$roots(delta[1L],delta[-1L],min(x),max(x))
    pair_roots[[k+(l-1L)*K]]<-rr
    all_roots <- c(all_roots,rr)
    if(l==k+1L) roots[[k]] <- rr
  }
  candidate_grid <- c(-Inf,sort(unique(all_roots)),Inf)
  Fc <- drm_cdf(fit,candidate_grid)
  dc <- t(Fc[1:m,,drop=FALSE]-Fc[2:K,,drop=FALSE])
  candidate <- ordered_path_cpp(dc)
  cuts <- candidate_grid[candidate$index]
  reason <- "nonregular_boundary_or_tied_cutpoints"
  if(abs(candidate$value-global$value)>1e-7) {
    cuts <- grid[global$index]; reason <- "candidate_roots_do_not_attain_global_value"
  }
  # Resolve sample-CDF plateaus using individual positive crossings when feasible.
  independent <- rep(NA_real_,m)
  for(i in seq_len(m)) {
    rr <- roots[[i]]
    if(length(rr)) {
      deriv <- as.vector(b$derivative(rr)%*%(theta[-1L,i+1L]-theta[-1L,i]))
      rr <- rr[deriv>1e-10]
      if(length(rr)) {
        ff <- drm_cdf(fit,rr); val <- ff[i,]-ff[i+1L,]
        independent[i] <- rr[which.max(val)]
      }
    }
  }
  if(all(is.finite(independent))&&all(diff(independent)>0)) {
    ff <- drm_cdf(fit,independent)
    val <- mean(ff[cbind(1:m,1:m)]-ff[cbind(2:K,1:m)])
    if(abs(val-global$value)<1e-7) cuts <- independent
  }
  stationary<-drm_regular_root_path(fit,pair_roots)
  if(!is.null(stationary)&&abs(stationary$value-global$value)<1e-7)
    cuts<-stationary$cuts
  # A stable active block a:b has f_a=f_{b+1}>f_j for every intervening class.
  # Its shared boundary solves the endpoint density crossing, not each adjacent
  # crossing. Transition points with zero multipliers are deliberately excluded.
  finite <- all(is.finite(cuts)); stable <- finite
  block_start <- block_end <- integer(m); margins <- numeric()
  tolerance <- 1e-8*(1+diff(range(x)))
  if(finite) {
    block <- cumsum(c(TRUE,diff(cuts)>tolerance))
    for(bl in unique(block)) {
      members <- which(block==bl); a <- min(members); end <- max(members)
      block_start[members] <- a; block_end[members] <- end
      t <- cuts[a]; delta <- theta[,end+1L]-theta[,a]
      g <- as.numeric(delta[1L]+b$feature(t)%*%delta[-1L])
      slope <- as.numeric(b$derivative(t)%*%delta[-1L])
      if(abs(g)>1e-6||slope<=1e-10)stable <- FALSE
      if(end>a)for(j in (a+1L):end) {
        margin <- as.numeric(c(1,b$feature(t))%*%(theta[,a]-theta[,j]))
        margins <- c(margins,margin)
        if(margin<=1e-8)stable <- FALSE
      }
    }
  }
  if(stable)reason <- if(any(block_end>block_start)) 'regular_stable_active_blocks' else 'regular_interior'
  else if(finite)reason <- 'nonregular_or_ambiguous_active_pattern'
  fc <- drm_cdf(fit,cuts)
  list(J=global$value,cuts=cuts,u=fc[cbind(1:m,1:m)],regular=stable,reason=reason,
       block_start=block_start,block_end=block_end,
       active_margins=margins,scalar_slopes_ordered=if(b$scalar)all(diff(theta[2L,])>1e-8) else NA,
       grid_value=global$value,candidate_value=candidate$value)
}

drm_work_Q <- function(fit,x) {
  cbind(1,sweep(fit$basis$feature(x),2L,fit$center,"-")%*%fit$B)
}

stratified_cov <- function(U,group,lambda) {
  V <- matrix(0,ncol(U),ncol(U))
  for(g in seq_along(lambda)) V <- V+lambda[g]*cov(U[group==g,,drop=FALSE])
  dimnames(V) <- list(colnames(U),colnames(U)); V
}

# Scalar DRM likelihood with per-class Fisher scaling of the Newton system.
# It is an invertible change of coordinates, without a penalty or ridge.
# Base functions drm_logit/drm_softmax are supplied by v2 drm_core.R.
conditioned_logit_system <- function(par,Z,y,K) {
  a<-drm_logit(par,Z,y,K,FALSE);n<-nrow(Z);p<-ncol(Z)
  stopifnot(p==2L)
  M<-matrix(0,p*(K-1L),p*(K-1L));Q<-vector('list',K)
  index<-function(k)((k-2L)*p+1L):((k-1L)*p)
  for(k in 2:K) {
    w<-a$P[,k]*(1-a$P[,k]);h<-mean(w)
    if(!is.finite(h)||h<1e-15)stop('conditional_information_degenerate')
    center<-sum(w*Z[,2L])/sum(w)
    scale<-sqrt(sum(w*(Z[,2L]-center)^2)/sum(w))
    if(!is.finite(scale)||scale<1e-15)stop('conditional_feature_degenerate')
    Mk<-matrix(c(1,0,-center/scale,1/scale),2L,2L)/sqrt(h)
    M[index(k),index(k)]<-Mk
    # Center directly rather than subtracting large terms in Z %*% Mk.
    Q[[k]]<-cbind(1,(Z[,2L]-center)/scale)/sqrt(h)
  }
  H<-matrix(0,ncol(M),ncol(M));score<-numeric(ncol(M))
  for(k in 2:K) {
    score[index(k)]<-colMeans(Q[[k]]*(as.numeric(y==k)-a$P[,k]))
    for(l in 2:K)H[index(k),index(l)]<-
      crossprod(Q[[k]],Q[[l]]*(a$P[,k]*(as.numeric(k==l)-a$P[,l])))/n
  }
  list(ll=a$ll,P=a$P,score=score,H=H,M=M,raw_score=a$score)
}

drm_fit_likelihood <- function(samples,basis,tol=1e-9,maxit=100L) {
  nk<-lengths(samples);K<-length(nk);n<-sum(nk)
  if(K<2L||any(nk<3L))stop('insufficient_group_sizes')
  x<-unlist(samples,use.names=FALSE);y<-rep(seq_len(K),nk);lambda<-nk/n
  if(any(!is.finite(x))||(basis$positive&&any(x<=0)))stop('invalid_marker_support')
  q<-basis$feature(x)
  if(ncol(q)!=1L)stop('conditioned_solver_requires_scalar_basis')
  center<-colMeans(q);scale<-apply(q,2L,sd)
  if(any(!is.finite(q))||any(!is.finite(scale))||any(scale<=0))stop('invalid_basis')
  qc<-sweep(sweep(q,2L,center,'-'),2L,scale,'/')
  dec<-svd(qc,nu=0)
  B<-diag(1/scale,nrow=length(scale))%*%dec$v%*%diag(sqrt(n)/dec$d,nrow=length(scale))
  Z<-cbind(1,sweep(q,2L,center,'-')%*%B);p<-ncol(Z)
  par<-as.vector(rbind(log(lambda[-1L]/lambda[1L]),matrix(0,p-1L,K-1L)))
  converged<-FALSE
  for(it in seq_len(maxit)) {
    a<-conditioned_logit_system(par,Z,y,K)
    if(max(abs(a$score))<tol){converged<-TRUE;break}
    if(rcond(a$H)<1e-12)stop('weak_conditioned_information_or_separation')
    delta<-as.vector(a$M%*%solve(a$H,a$score));rate<-1
    repeat {
      candidate<-par+rate*delta
      aa<-drm_logit(candidate,Z,y,K,FALSE)
      if(is.finite(aa$ll)&&aa$ll>=a$ll-1e-13)break
      rate<-rate/2
      if(rate<2^-25)stop('conditioned_line_search_failed')
    }
    par<-candidate
  }
  if(!converged)stop('conditioned_likelihood_not_converged')
  if(rcond(a$H)<1e-12)stop('weak_conditioned_information_at_solution')
  tw<-cbind(0,matrix(par,p,K-1L));tw[1L,-1L]<-tw[1L,-1L]-log(lambda[-1L]/lambda[1L])
  raw_beta<-B%*%tw[-1L,,drop=FALSE]
  raw_theta<-rbind(tw[1L,]-as.vector(center%*%raw_beta),raw_beta)
  weights<-sweep(a$P,2L,lambda,'/')
  if(max(abs(colMeans(weights)-1))>1e-6)stop('mass_normalization_failed')
  ord<-order(x)
  cdf_cumulative<-rbind(rep(0,K),apply(weights[ord,,drop=FALSE],2L,cumsum)/n)
  H<-drm_logit(par,Z,y,K,TRUE)$H
  Hinv<-a$M%*%solve(a$H)%*%t(a$M)
  list(x=x,y=y,n=n,nk=nk,K=K,lambda=lambda,basis=basis,theta=raw_theta,
       theta_work=tw,Z=Z,P=a$P,weights=weights,H=H,Hinv=Hinv,
       center=center,B=B,loglik=n*a$ll,score_error=max(abs(a$raw_score)),
       conditioned_score_error=max(abs(a$score)),iterations=it,samples=samples,
       sorted_x=x[ord],cdf_cumulative=cdf_cumulative,
       conditioned_information_rcond=rcond(a$H),solver='Fisher-scaled-Newton')
}
BC_DRM_VERSION <- '3.1-conditioned-shared-transformation'

transform_terms <- function(x,kappa,family=c('boxcox','exponential')) {
  family<-match.arg(family)
  if(any(!is.finite(x))||(family=='boxcox'&&any(x<=0)))stop('invalid_transform_domain')
  a<-if(family=='boxcox')log(x) else x
  z<-kappa*a;small<-abs(z)<.01
  E1<-E2<-E3<-numeric(length(x))
  u<-z[small]
  E1[small]<-1+u/2+u^2/6+u^3/24+u^4/120+u^5/720+u^6/5040
  E2[small]<-.5+u/3+u^2/8+u^3/30+u^4/144+u^5/840+u^6/5760
  E3[small]<-1/3+u/4+u^2/10+u^3/36+u^4/168+u^5/960+u^6/6480
  j<-which(!small)
  if(length(j)) {
    u<-z[j];e<-exp(u)
    E1[j]<-expm1(u)/u
    E2[j]<-(e*(u-1)+1)/u^2
    E3[j]<-(e*(u^2-2*u+2)-2)/u^3
  }
  list(q=a*E1,dk=a^2*E2,dkk=a^3*E3,
       dx=exp(z)*(if(family=='boxcox')1/x else 1))
}

transform_inverse <- function(t,kappa,family=c('boxcox','exponential')) {
  family<-match.arg(family)
  a<-rep(NA_real_,length(t))
  if(kappa==0)a<-t else {
    ok<-1+kappa*t>0
    a[ok]<-log1p(kappa*t[ok])/kappa
  }
  if(family=='boxcox')exp(a) else a
}

transformation_basis <- function(kappa,family=c('boxcox','exponential'),positive_marker=NULL) {
  family<-match.arg(family);force(kappa);force(family)
  if(is.null(positive_marker))positive_marker<-family=='boxcox'
  feature<-function(x)matrix(transform_terms(x,kappa,family)$q,ncol=1L)
  derivative<-function(x)matrix(transform_terms(x,kappa,family)$dx,ncol=1L)
  roots<-function(a,b,lo,hi) {
    if(abs(b[1L])<1e-14)return(numeric())
    z<-transform_inverse(-a/b[1L],kappa,family)
    z[is.finite(z)&z>=lo&z<=hi]
  }
  list(name=paste0(family,'_kappa_',format(kappa,digits=8)),
    feature=feature,derivative=derivative,roots=roots,scalar=TRUE,
    positive=positive_marker,kappa=kappa,family=family,
    kappa_derivative=function(x)transform_terms(x,kappa,family)$dk)
}

profile_transformation <- function(samples,family=c('boxcox','exponential'),
                     bounds=NULL,grid_size=NULL,tol=1e-6,positive_marker=NULL) {
  family<-match.arg(family);n<-sum(lengths(samples))
  if(is.null(bounds))bounds<-if(family=='boxcox')c(-1,3) else c(-1,2)
  if(length(bounds)!=2L||bounds[1L]>=bounds[2L])stop('invalid_kappa_bounds')
  if(is.null(grid_size))grid_size<-4L*ceiling(log(n))+1L
  stopifnot(grid_size>=5L)
  cache<-new.env(parent=emptyenv())
  evaluate<-function(k) {
    key<-sprintf('%.16g',k)
    if(exists(key,cache,inherits=FALSE))return(get(key,cache,inherits=FALSE))
    message<-''
    fit<-tryCatch(drm_fit_likelihood(samples,transformation_basis(k,family,positive_marker),
                    tol=1e-10,maxit=100L),error=function(e){message<<-conditionMessage(e);NULL})
    if(is.null(fit))ans<-list(kappa=k,value=-Inf,gradient=NA_real_,fit=NULL,status=message)
    else {
      beta<-fit$theta[2L,];bar<-as.vector(fit$P%*%beta)
      gradient<-mean(transform_terms(fit$x,k,family)$dk*(beta[fit$y]-bar))
      ans<-list(kappa=k,value=fit$loglik,gradient=gradient,fit=fit,status='ok')
    }
    assign(key,ans,cache);ans
  }
  grid<-seq(bounds[1L],bounds[2L],length.out=grid_size)
  values<-vapply(grid,function(k)evaluate(k)$value,numeric(1))
  if(!any(is.finite(values)))stop('all_profile_grid_fits_failed')
  local<-which(values>=c(-Inf,head(values,-1L))&values>=c(tail(values,-1L),-Inf))
  candidates<-grid[unique(c(local,1L,length(grid)))]
  refinement<-character()
  # Each sampled local peak is refined once. Overlapping optimizations around
  # the three largest neighboring grid values did duplicate work in v3.0.
  for(j in local) {
    interval<-grid[c(max(1L,j-1L),min(length(grid),j+1L))]
    objective<-function(k) {v<-evaluate(k)$value;if(is.finite(v))-v else 1e100}
    gl<-evaluate(interval[1L])$gradient;gu<-evaluate(interval[2L])$gradient
    root<-NULL
    if(is.finite(gl)&&is.finite(gu)&&gl>0&&gu<0)
      root<-tryCatch(uniroot(function(k)evaluate(k)$gradient,interval,
                             tol=min(tol,.01/n),maxiter=150L)$root,
                     error=function(e)NULL)
    if(!is.null(root)&&evaluate(root)$value>=values[j]-1e-8) {
      candidates<-c(candidates,root);refinement<-c(refinement,'profile_score_root')
    } else {
      opt<-tryCatch(optimize(objective,interval,tol=min(tol,.01/n)),error=function(e)NULL)
      if(!is.null(opt))candidates<-c(candidates,opt$minimum)
      refinement<-c(refinement,'bounded_objective_fallback')
    }
  }
  entries<-lapply(unique(candidates),evaluate)
  best<-entries[[which.max(vapply(entries,`[[`,numeric(1),'value'))]]
  all<-lapply(ls(cache),function(key)get(key,cache,inherits=FALSE))
  table<-do.call(rbind,lapply(all,function(z)data.frame(kappa=z$kappa,
    loglik=z$value,profile_score=z$gradient,status=z$status)))
  table<-table[order(table$kappa),]
  boundary<-min(best$kappa-bounds[1L],bounds[2L]-best$kappa)<=max(10*tol,1e-5*diff(bounds))
  list(kappa=best$kappa,fit=best$fit,loglik=best$value,score=best$gradient,
       boundary=boundary,bounds=bounds,grid_size=grid_size,evaluations=nrow(table),
       refinement_methods=refinement,profile=table)
}

# Expected conditional information, not the observed Hessian of the nonlinear
# logit objective. The additional residual-Hessian term has zero model mean.
shared_transform_information <- function(fit,kappa,family) {
  K<-fit$K;p0<-ncol(fit$Z)*(K-1L)
  term<-transform_terms(fit$x,kappa,family);beta<-fit$theta[2L,]
  bar<-as.vector(fit$P%*%beta);centered<-sweep(matrix(beta,fit$n,K,byrow=TRUE),1L,bar,'-')
  cross<-unlist(lapply(2:K,function(k)
    colMeans(fit$Z*(fit$P[,k]*centered[,k]*term$dk))))
  hkk<-mean(term$dk^2*rowSums(fit$P*centered^2))
  A<-fit$Hinv;v<-as.vector(A%*%cross)
  information<-unname(hkk-sum(cross*v))
  H<-rbind(cbind(fit$H,cross),c(cross,hkk))
  good<-is.finite(information)&&information>1e-12&&
        information/max(hkk,.Machine$double.eps)>1e-9
  inverse<-if(good)rbind(cbind(A+tcrossprod(v)/information,-v/information),
                         c(-v/information,1/information)) else matrix(NA_real_,p0+1L,p0+1L)
  list(H=H,inverse=inverse,nuisance_inverse=A,cross=cross,
       profile_information=information,profile_ratio=information/max(hkk,.Machine$double.eps),
       regular=good,dk=term$dk,dkk=term$dkk,beta=beta,bar_beta=bar)
}

shared_transform_scores <- function(fit,info,group=fit$y) {
  if(length(group)==1L)group<-rep(group,fit$n)
  nuisance<-do.call(cbind,lapply(2:fit$K,function(k)
    fit$Z*(as.numeric(group==k)-fit$P[,k])))
  cbind(nuisance,info$dk*(info$beta[group]-info$bar_beta))
}

# The numerical whitening map is held fixed when differentiating this objective.
# Used for an independent joint-score / observed-Hessian audit.

shared_densities_at_cuts <- function(fit,cuts) {
  positive<-fit$basis$positive
  x<-if(positive)log(fit$x) else fit$x
  at<-if(positive)log(cuts) else cuts
  scales<-c(sd(x),IQR(x)/1.349);scales<-scales[is.finite(scales)&scales>0]
  h<-.9*min(scales)*fit$n^(-.2)
  mixture<-vapply(at,function(t)mean(dnorm((x-t)/h))/h,numeric(1))
  if(positive)mixture<-mixture/cuts
  eta<-drm_work_Q(fit,cuts)%*%fit$theta_work
  eta<-sweep(eta,2L,log(fit$lambda),'+')
  A<-sweep(drm_softmax(eta),2L,fit$lambda,'/')
  list(densities=A*mixture,bandwidth=h)
}

shared_target_components <- function(fit) {
  K<-fit$K;m<-K-1L;n<-fit$n;p0<-ncol(fit$Z)*m;p<-p0+1L
  cuts<-unname(fit$estimates[2:K]);info<-fit$transformation_information
  G<-DU<-DV<-matrix(0,m,p);BU<-BV<-matrix(0,n,m)
  density<-shared_densities_at_cuts(fit,cuts)
  fu<-density$densities[cbind(1:m,1:m)]
  fv<-density$densities[cbind(1:m,2:K)]
  index<-function(k)((k-2L)*2L+1L):((k-1L)*2L)
  Dcdf<-function(k,t) {
    v<-fit$weights[,k]*(fit$x<=t)
    c(unlist(lapply(2:K,function(j)
      colMeans(fit$Z*(v*(as.numeric(k==j)-fit$P[,j]))))),
      mean(v*info$dk*(info$beta[k]-info$bar_beta)))
  }
  for(i in 1:m) {
    t<-cuts[i];Q<-as.vector(drm_work_Q(fit,t))
    terms<-transform_terms(t,fit$kappa,fit$transformation_family)
    denominator<-(info$beta[i+1L]-info$beta[i])*terms$dx
    if(i>1L)G[i,index(i)]<-Q/denominator
    G[i,index(i+1L)]<- -Q/denominator
    G[i,p]<- -terms$dk/terms$dx
    DU[i,]<-Dcdf(i,t);DV[i,]<-Dcdf(i+1L,t)
    BU[,i]<-fit$weights[,i]*(fit$x<=t)
    BV[,i]<-fit$weights[,i+1L]*(fit$x<=t)
  }
  CU<-DU+G*fu;CV<-DV+G*fv
  CP<-matrix(0,K,p);BP<-matrix(0,n,K)
  CP[1L,]<-CU[1L,];BP[,1L]<-BU[,1L]
  if(K>2L)for(i in 2:(K-1L)) {
    CP[i,]<-CU[i,]-CV[i-1L,];BP[,i]<-BU[,i]-BV[,i-1L]
  }
  CP[K,]<- -CV[m,];BP[,K]<- -BV[,m]
  coefficient<-rbind(colMeans(DU-DV),G,CU,CV,CP)
  base<-cbind(rowMeans(BU-BV),matrix(0,n,m),BU,BV,BP)
  names<-c('J',paste0('c',1:m),paste0('u',1:m),paste0('v',1:m),paste0('P',1:K))
  rownames(coefficient)<-colnames(base)<-names
  L<-as.vector(coefficient[,p]-coefficient[,1:p0,drop=FALSE]%*%
                              (info$nuisance_inverse%*%info$cross))
  names(L)<-names
  list(base=base,coefficient=coefficient,G=G,DU=DU,DV=DV,
       density_u=fu,density_v=fv,bandwidth=density$bandwidth,L=L)
}

shared_raw_influence <- function(fit,group=fit$y,freeze_kappa=FALSE) {
  S<-shared_transform_scores(fit,fit$transformation_information,group)
  B<-fit$influence_components$coefficient;base<-fit$influence_components$base
  if(freeze_kappa) {
    p0<-ncol(S)-1L
    base+S[,1:p0,drop=FALSE]%*%fit$transformation_information$nuisance_inverse%*%
      t(B[,1:p0,drop=FALSE])
  } else base+S%*%fit$transformation_information$inverse%*%t(B)
}

shared_covariance <- function(fit,mode=c('fitted_model','strata')) {
  mode<-match.arg(mode);p<-length(fit$estimates)
  V<-V0<-matrix(0,p,p)
  if(mode=='strata') {
    V<-stratified_cov(shared_raw_influence(fit),fit$y,fit$lambda)
    V0<-stratified_cov(shared_raw_influence(fit,freeze_kappa=TRUE),fit$y,fit$lambda)
  } else for(g in 1:fit$K) {
    probability<-fit$weights[,g]/sum(fit$weights[,g])
    for(known in c(FALSE,TRUE)) {
      U<-shared_raw_influence(fit,g,freeze_kappa=known)
      centered<-sweep(U,2L,colSums(U*probability),'-')
      C<-crossprod(centered,centered*probability)
      if(known)V0<-V0+fit$lambda[g]*C else V<-V+fit$lambda[g]*C
    }
  }
  dimnames(V)<-dimnames(V0)<-list(names(fit$estimates),names(fit$estimates))
  price<-tcrossprod(fit$influence_components$L)/
    fit$transformation_information$profile_information
  list(covariance=V/fit$n,known_kappa_covariance=V0/fit$n,
       transformation_price=price/fit$n,
       price_identity_error=max(abs(V-V0-price)),mode=mode)
}

shared_intervals <- function(estimate,covariance,K,positive=FALSE) {
  se<-sqrt(pmax(0,diag(covariance)));z<-qnorm(.975)
  raw<-cbind(lower=estimate-z*se,upper=estimate+z*se);link<-raw
  probability<-setdiff(seq_along(estimate),2:K)
  for(j in probability) {
    if(estimate[j]>0&&estimate[j]<1)
      link[j,]<-plogis(qlogis(estimate[j])+c(-1,1)*z*se[j]/(estimate[j]*(1-estimate[j])))
    else link[j,]<-pmin(1,pmax(0,raw[j,]))
  }
  if(positive)for(j in 2:K)if(is.finite(estimate[j])&&estimate[j]>0)
    link[j,]<-exp(log(estimate[j])+c(-1,1)*z*se[j]/estimate[j])
  list(se=se,ci=raw,ci_transformed=link)
}

fit_shared_drm <- function(samples,family=c('boxcox','exponential'),bounds=NULL,
                      grid_size=NULL,positive_marker=NULL,order_unknown=FALSE,
                      covariance=c('fitted_model','strata'),profile_tol=1e-6) {
  family<-match.arg(family);covariance<-match.arg(covariance)
  prof<-profile_transformation(samples,family,bounds,grid_size,tol=profile_tol,
                               positive_marker=positive_marker)
  fit<-prof$fit;ord<-seq_along(samples)
  if(order_unknown) {
    ord<-order(fit$theta[2L,])
    if(any(ord!=seq_along(ord)))fit<-drm_fit_likelihood(samples[ord],
      transformation_basis(prof$kappa,family,positive_marker),tol=1e-10,maxit=100L)
  }
  fit$mass_error<-max(abs(colMeans(fit$weights)-1))
  # Remove only numerical intercept-score error in the distribution masses.
  # At an exact MELE these divisors are all one; their first-order IF is zero.
  fit$cdf_cumulative<-sweep(fit$cdf_cumulative,2L,colMeans(fit$weights),'/')
  cut<-drm_thresholds(fit);K<-fit$K;m<-K-1L
  F<-drm_cdf(fit,cut$cuts)
  u<-F[cbind(1:m,1:m)];v<-F[cbind(2:K,1:m)]
  correct<-c(u[1L],if(m>1L)u[2:m]-v[1:(m-1L)],1-v[m])
  fit$estimates<-c(J=mean(u-v),setNames(cut$cuts,paste0('c',1:m)),
    setNames(u,paste0('u',1:m)),setNames(v,paste0('v',1:m)),setNames(correct,paste0('P',1:K)))
  fit$kappa<-prof$kappa;fit$transformation_family<-family
  fit$profile_diagnostics<-prof[names(prof)!='fit']
  fit$class_order<-ord;fit$threshold_diagnostics<-cut
  fit$transformation_information<-shared_transform_information(fit,fit$kappa,family)
  reasons<-character()
  if(anyDuplicated(cut$cuts))reasons<-c(reasons,'merged_cutpoints')
  if(!cut$regular)reasons<-c(reasons,cut$reason)
  if(!isTRUE(cut$scalar_slopes_ordered))reasons<-c(reasons,'class_order_not_strict')
  if(prof$boundary)reasons<-c(reasons,'transformation_at_search_boundary')
  if(!fit$transformation_information$regular)reasons<-c(reasons,'weak_transformation_information')
  if(abs(prof$score)>max(5e-6,1e-3/sqrt(fit$n)))reasons<-c(reasons,'profile_score_not_small')
  if(fit$mass_error>1e-6)reasons<-c(reasons,'mass_normalization_error')
  if(abs(cut$grid_value-fit$estimates['J'])>1e-7)reasons<-c(reasons,'root_not_global_optimum')
  fit$regular<-!length(reasons);fit$reason<-if(fit$regular)'regular_shared_transformation' else paste(reasons,collapse=';')
  p<-length(fit$estimates)
  fit$covariance<-fit$known_kappa_covariance<-matrix(NA_real_,p,p)
  fit$se<-rep(NA_real_,p);fit$ci<-fit$ci_transformed<-matrix(NA_real_,p,2L)
  fit$kappa_se<-NA_real_;fit$kappa_ci<-c(NA_real_,NA_real_)
  # Transformation inference does not require the estimated class slopes to
  # retain their population order in this particular sample.
  fit$transformation_regular<-isTRUE(fit$transformation_information$regular)&&
    !prof$boundary&&abs(prof$score)<=max(5e-6,1e-3/sqrt(fit$n))&&fit$mass_error<=1e-6
  if(fit$transformation_regular) {
    fit$kappa_se<-1/sqrt(fit$n*fit$transformation_information$profile_information)
    fit$kappa_ci<-fit$kappa+c(-1,1)*qnorm(.975)*fit$kappa_se
  }
  if(fit$regular) {
    fit$influence_components<-shared_target_components(fit)
    cv<-shared_covariance(fit,covariance);fit[names(cv)]<-cv
    ints<-shared_intervals(fit$estimates,fit$covariance,K,fit$basis$positive);fit[names(ints)]<-ints
    fit$freeze_kappa_intervals<-shared_intervals(fit$estimates,fit$known_kappa_covariance,K,fit$basis$positive)
  }
  fit$algorithm_version<-BC_DRM_VERSION
  fit
}
