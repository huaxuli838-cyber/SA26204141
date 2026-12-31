\name{youden_drm}
\alias{youden_drm}
\title{Profiled Box-Cox density ratios for ordered classes}
\description{Jointly estimate the common power transformation, class density ratios,
normalized Youden index, ordered thresholds and class-specific accuracy.}
\usage{youden_drm(samples, bounds = c(-1, 3), grid_size = 17L)}
\arguments{
\item{samples}{Independent samples listed from lowest to highest disease severity.
Supply at least two numeric vectors. Each needs at least three finite positive
values and nonzero variation. Larger values indicate greater severity.}
\item{bounds}{Two finite increasing endpoints for the power search.}
\item{grid_size}{Integer of at least five. Number of initial grid points before local refinement.}}
\details{Log density ratios relative to class one are affine functions of
\eqn{(x^\kappa-1)/\kappa}, with log at zero. A multinomial logit profile fit
uses sample fractions as offsets. The ordered grid solution checks the
fitted density crossings. The grid search for the power is numerical and can
miss a narrow maximum. Complete separation may prevent estimation.
Pointwise intervals require correct specification, positive limiting sample
fractions, identifiable interior parameters, nonsingular information and
distinct interior transverse crossings. Diagnostics do not test model fit.
The covariance includes estimation of the power. Probability intervals use
the logit scale in the interior and cutpoint intervals use the log scale.}
\value{List with \code{J}, \code{cuts}, \code{correct} as in \code{\link{youden_empirical}}
but calculated from fitted distributions, power \code{kappa}, intercept and slope
matrix \code{theta} (classes in columns), \code{regular} and diagnostic \code{reason}.
The vector \code{estimates} contains J, cuts, left and right adjacent CDF values
(u and v), and class accuracies (P). The corresponding \code{se}, pointwise
95 percent limits \code{ci} and \code{covariance} are missing for irregular fits.
\code{profile} records trial powers and log likelihoods. \code{mass_error} is
the largest absolute deviation of fitted total masses from one before rescaling.}
\seealso{\code{\link{youden_empirical}}}
\examples{
set.seed(4141)
s <- lapply(0:2, function(mu) rlnorm(160, mu))
fit <- youden_drm(s)
fit$reason
if (fit$regular) fit$ci[c("J","c1","c2"), ]
}
