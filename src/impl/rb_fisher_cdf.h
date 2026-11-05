#pragma once
#include <cmath>

// Integer-shape chi-squared upper tail, retaining the original recurrence.
static inline double chi2_2dof_sf(int m,double x) {
  const double u=.5*x;
  double p=std::exp(-u);
  if (p==0. && std::isfinite(u)) return 0.;
  double q=p;
  for (int i=1;i<m;++i) { p*=u/(double)i;q+=p; }
  return q;
}

static inline double chi2_2dof_cdf(int m,double x) {
  const double u=.5*x;
  // Q = Pr[Poisson(u) <= m-1]. Markov's inequality at exp(-theta X),
  // theta=ln(2) or ln(4), bounds it by exp((m-1)*theta-u*(1-exp(-theta))).
  // 0.694 and 1.387 round theta UP; using m instead of m-1 is conservative.
  // Q < exp(-40) < 2^-54 guarantees 1-Q rounds to exactly 1 in binary64.
  // Only bypass the CDF recurrence in that already-rounded region; the upper
  // tail mode must retain its small probabilities and does not use this test.
  if (m>=16 && std::isfinite(u) &&
      (.5*u>.694*m+40. || .75*u>1.387*m+40.)) return 1.;
  const double v=1.-chi2_2dof_sf(m,x);
  return v<0. ? 0. : v;
}
