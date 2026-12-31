\name{ordered_path_cpp}
\alias{ordered_path_cpp}
\title{Maximum mean score along a nondecreasing path}
\description{Compiled dynamic program using prefix maxima and backtracking.}
\usage{ordered_path_cpp(scores)}
\arguments{\item{scores}{Nonempty finite numeric matrix. Rows are ordered grid candidates and columns are consecutive cutpoints.}}
\details{Select one row per column with nondecreasing indices. Time and storage
are linear in the number of cells. Tied maxima prefer the earliest row at
each backtracking step.}
\value{List with maximum mean \code{value} and one-based row vector \code{index}.}
\seealso{\code{\link{youden_empirical}}}
\examples{
ordered_path_cpp(cbind(c(0,.2,.5), c(0,.7,.1)))
}
