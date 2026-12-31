\name{gibbs_cpp}
\alias{gibbs_cpp}
\title{Binomial and beta Gibbs updates}
\description{Generate a two-coordinate chain using the R random number stream.}
\usage{gibbs_cpp(steps, n, a, b, y0)}
\arguments{
\item{steps}{Positive integer number of updates.}
\item{n}{Nonnegative integer binomial size.}
\item{a,b}{Positive finite beta prior shapes.}
\item{y0}{Initial probability in the unit interval.}}
\details{Draw X from a binomial with probability given by the previous Y.
Then draw Y from the beta distribution with shapes X+a and n-X+b.
No warmup draws are discarded. Successive rows are correlated.}
\value{Numeric matrix with one row per update and columns X and Y.}
\examples{
set.seed(41)
head(gibbs_cpp(100L, 10L, 2, 3, .5))
}
