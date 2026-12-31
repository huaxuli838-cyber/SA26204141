\name{youden_empirical}
\alias{youden_empirical}
\title{Empirical ordered Youden index}
\description{Find globally optimal ordered cutpoints on the pooled empirical support.}
\usage{youden_empirical(samples)}
\arguments{\item{samples}{List of at least two nonempty finite numeric vectors in increasing disease order.}}
\details{An observation equal to a cutpoint goes to the lower class. The objective
is the sum of class-specific correct probabilities minus one, divided by the
number of cutpoints. Equal cuts allow empty intermediate regions. The grid starts
at negative infinity. A tie is resolved by the smallest final grid index, then
the smallest preceding index, recursively. A grid maximizer need not be unique.}
\value{A list with normalized index \code{J}, nondecreasing \code{cuts} and
class-specific correct fractions \code{correct}.}
\seealso{\code{\link{youden_drm}}, \code{\link{ordered_path_cpp}}}
\examples{
s <- list(c(1,2,2), c(2,3,4), c(4,5,6))
z <- youden_empirical(s)
z
stopifnot(abs(sum(z$correct) - 1 - 2*z$J) < 1e-10)
}
