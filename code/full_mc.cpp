// Full excess-layer probability P(log Z+ > zK) by conditioning on the number N of exceedances
// in the parity cone {1<=i<=n, |x|<=i}. N ~ Binomial(Nsites,p) (Poisson approx is exact enough).
// k=1 term exact (single-site sum); k>=2 by Monte Carlo with exact sparse chain expansion (log space).
// Pure Pareto tail Fbar(u)=u^-alpha, u>=1.
// Standard errors (binomial, independent over k): se(full), se(singles), and se of the paired
// difference full - singles (single-site events form a subset of the full event in every sample).
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>
#include <algorithm>
#include <array>
double lk(long t,long x){ if(t<=0) return -INFINITY; x=std::labs(x); if(x>t||((t+x)&1)) return -INFINITY;
  return std::lgamma(t+1.)-std::lgamma((t+x)/2.+1)-std::lgamma((t-x)/2.+1)-t*std::log(2.);}
double lse(double a,double b){ if(a==-INFINITY) return b; if(b==-INFINITY) return a; double m=std::max(a,b); return m+std::log(std::exp(a-m)+std::exp(b-m));}
int main(int argc,char**argv){
  const double alpha=6,beta=2,z=1;
  long ns[]={512,2048,8192}; double kf[]={1.0,1.0,1.0};
  std::mt19937_64 rng(20261209);
  for(int c=0;c<3;c++){
    long n=ns[c]; double K=kf[c]*std::cbrt((double)n);
    double p=std::pow(K,-alpha), lam=n*std::sqrt(n*K)*p;
    double Nsites=n*(n+3)/2.0, mu=Nsites*p;
    double thr=z*K+std::log1p(-std::exp(-z*K));
    // single-site probabilities: Ps(i,x)=P(omega>need | ...) unconditional
    double S=0, logmiss=0;
    for(long i=1;i<=n;i++) for(long x=i%2;x<=i;x+=2){ double lp=lk(i,x); double A=thr-lp;
      double need=K+(A+std::log1p(std::exp(-A)))/beta; double q=std::pow(need,-alpha); int m=x?2:1;
      S+=m*q; logmiss+=m*std::log1p(-q);}
    double Punion=-std::expm1(logmiss);
    // P(E|N=1) = S/(Nsites p)
    double PE = mu*std::exp(-mu)*S/(Nsites*p);
    // sampling of uniform sites in cone
    std::uniform_real_distribution<double> U(0,1);
    auto site=[&](long&i,long&x){ // P(i) ∝ i+1
      while(true){ double r=U(rng)*Nsites; // invert approx then fix
        long ii=(long)std::floor((-3+std::sqrt(9+8*r))/2)+1; if(ii<1)ii=1; if(ii>n)ii=n;
        // accept-reject to make exact: propose ii uniform-ish; simpler: rejection from uniform (i,j) in [1,n]x[0,n]
        (void)ii; long a=1+(long)(U(rng)*n), j=(long)(U(rng)*(n+1)); if(j>a) continue; i=a; x=-a+2*j; return;}
    };
    double extra=0, extraU=0, varF=0, varU=0, varD=0; int reps=200000;
    double pk=mu*std::exp(-mu);
    for(int k=2;k<=8;k++){
      pk*=mu/k; long hit=0, hitU=0;
      for(int r=0;r<reps;r++){
        std::vector<std::array<double,3>> pts(k);
        for(int s=0;s<k;s++){ long i,x; site(i,x); double w=K*std::pow(1-U(rng),-1/alpha); pts[s]={(double)i,(double)x,w};}
        std::sort(pts.begin(),pts.end());
        std::vector<double> la(k); double lz=0; bool single=false;
        for(int s=0;s<k;s++){ long i=pts[s][0],x=pts[s][1]; double Y=pts[s][2]-K;
          double lg=beta*Y+std::log(-std::expm1(-beta*Y)); double sub=lk(i,x);
          if(sub+lg>thr) single=true;
          for(int e=0;e<s;e++){ long j=pts[e][0],y=pts[e][1]; if(j<i) sub=lse(sub,la[e]+lk(i-j,x-y)); }
          la[s]=sub+lg; lz=lse(lz,la[s]); }
        if(lz>z*K) hit++; if(single) hitU++; }
      extra+=pk*hit/(double)reps; extraU+=pk*hitU/(double)reps;
      { double h=hit/(double)reps, hu=hitU/(double)reps, d=(hit-hitU)/(double)reps;
        varF+=pk*pk*h*(1-h)/reps; varU+=pk*pk*hu*(1-hu)/reps; varD+=pk*pk*d*(1-d)/reps; }
      printf("  n=%ld k=%d P(N=k)=%.3e P(E|k)=%.5f P(single|k)=%.5f\n",n,k,pk,hit/(double)reps,hitU/(double)reps);
    }
    double PEfull=PE+extra, PEsingle=PE+extraU;
    printf("n=%ld K=%.3f lambda=%.4f mu=%.3f  full/lambda=%.6f  singles-within-config/lambda=%.6f  union-of-singles/lambda=%.6f  (full-union)/lambda^2=%.3f\n",
      n,K,lam,mu,PEfull/lam,PEsingle/lam,Punion/lam,(PEfull-PEsingle)/(lam*lam));
    printf("n=%ld  se(full)/lambda=%.6f  se(singles)/lambda=%.6f  (full-union)/lambda=%+.6f  (full-singles)/lambda=%.6f +- %.6f  multi-site share (full-singles)/full=%.3f%% +- %.3f%%\n",
      n,std::sqrt(varF)/lam,std::sqrt(varU)/lam,(PEfull-Punion)/lam,(PEfull-PEsingle)/lam,std::sqrt(varD)/lam,100*(PEfull-PEsingle)/PEfull,100*std::sqrt(varD)/PEfull);
  }
}
