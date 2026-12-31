check_groups <- function(samples, positive = FALSE) {
  valid <- function(x) is.numeric(x) && is.null(dim(x)) &&
    length(x) >= (if (positive) 3L else 1L) && all(is.finite(x)) &&
    (!positive || (all(x > 0) && length(unique(x)) > 1L))
  if (!is.list(samples) || is.data.frame(samples) || length(samples) < 2L ||
      !all(vapply(samples, valid, logical(1))))
    stop("Supply at least two finite numeric samples. DRM needs three or more positive observations and variation per class.")
  unname(lapply(samples, as.numeric))
}

youden_empirical <- function(samples) {
  samples <- check_groups(samples)
  grid <- c(-Inf, sort(unique(unlist(samples))))
  F <- vapply(samples, function(x) findInterval(grid, sort(x))/length(x),
              numeric(length(grid)))
  m <- length(samples)-1L
  path <- ordered_path_cpp(F[,seq_len(m),drop=FALSE]-F[,seq_len(m)+1L,drop=FALSE])
  cuts <- grid[path$index]
  correct <- vapply(seq_along(samples), function(i)
    mean(samples[[i]] > c(-Inf,cuts)[i] & samples[[i]] <= c(cuts,Inf)[i]), numeric(1))
  list(J=path$value, cuts=cuts, correct=correct)
}

youden_drm <- function(samples, bounds = c(-1, 3), grid_size = 17L) {
  samples <- check_groups(samples, TRUE)
  if (!is.numeric(bounds) || length(bounds)!=2L || any(!is.finite(bounds)) ||
      diff(bounds)<=0 || !is.numeric(grid_size) || length(grid_size)!=1L ||
      !is.finite(grid_size) || grid_size<5 || grid_size!=floor(grid_size))
    stop("Check bounds and grid size")
  f <- fit_shared_drm(samples, family="boxcox", bounds=bounds, grid_size=grid_size)
  K <- length(samples)
  ids <- names(f$estimates)
  names(f$se) <- ids
  dimnames(f$ci_transformed) <- list(ids,c("lower","upper"))
  dimnames(f$covariance) <- list(ids,ids)
  list(J=unname(f$estimates[1]), cuts=unname(f$estimates[2:K]),
       correct=unname(f$estimates[paste0("P",seq_len(K))]),
       kappa=f$kappa, theta=f$theta, regular=f$regular, reason=f$reason,
       estimates=f$estimates, se=f$se, ci=f$ci_transformed, covariance=f$covariance,
       profile=f$profile_diagnostics$profile, mass_error=f$mass_error)
}
