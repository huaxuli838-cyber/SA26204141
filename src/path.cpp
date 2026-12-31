#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
List ordered_path_cpp(NumericMatrix scores) {
  const int n = scores.nrow(), m = scores.ncol();
  if (!n || !m) stop("Empty matrix");
  for (double z : scores) if (!R_FINITE(z)) stop("Non-finite score");
  IntegerMatrix parent(n,m);
  NumericVector prev = scores(_,0), next(n);
  for (int j=1; j<m; ++j) {
    checkUserInterrupt();
    int best=0;
    for (int i=0; i<n; ++i) {
      if (prev[i]>prev[best]) best=i;
      parent(i,j)=best;
      next[i]=prev[best]+scores(i,j);
    }
    std::swap(prev,next);
  }
  int last=0;
  for (int i=1; i<n; ++i) if (prev[i]>prev[last]) last=i;
  double value=prev[last]/m;
  IntegerVector index(m);
  for (int j=m-1; j>=0; --j) {
    index[j]=last+1;
    last=parent(last,j);
  }
  return List::create(_["value"]=value,_["index"]=index);
}
