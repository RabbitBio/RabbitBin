#include "../src/impl/rb_fisher_cdf.h"
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>

static double reference(int m,double x) {
  const double u=.5*x;
  double p=std::exp(-u),q=p;
  for (int i=1;i<m;++i) { p*=u/(double)i;q+=p; }
  const double v=1.-q;
  return v<0. ? 0. : v;
}

int main() {
  std::mt19937_64 rng(472);
  auto check=[](int m,double x) {
    const double expected=reference(m,x),actual=chi2_2dof_cdf(m,x);
    if (expected!=actual) {
      std::cerr<<"CDF changed at m="<<m<<" x="<<x<<'\n';
      return false;
    }
    return true;
  };
  for (int m=0;m<=2048;++m) {
    for (double u:{0.,1e-10,1.,double(m),2.*m,4.*m,750.,1500.})
      if (!check(m,2*u)) return 1;
    for (double u:{2*(.694*m+40),4./3*(1.387*m+40)})
      for (double shifted:{std::nextafter(u,0.),u,std::nextafter(u,INFINITY)})
        if (!check(m,2*shifted)) return 1;
  }
  for (int i=0;i<100000;++i) {
    const int m=1+rng()%2048;
    const double u=std::exp(std::uniform_real_distribution<double>(-20,9)(rng));
    if (!check(m,2*u)) return 1;
  }
  std::cout<<"Fisher CDF remains bit-identical, including both shortcut boundaries\n";
}
