// (a) closed form of I(z) vs brute 2D quadrature (y = tan substitution);
// (b) single-site ratio (1/lambda) * sum_{i,x} P(one site alone gives log Z+ > zK), n=K^3,
//     exact binomial log kernel, midpoint stride quadrature in i and x (smooth on scales n, R).
//     This is a quadrature, not an exact sum; code/exactsum.cpp gives the exact sum for K<=50.
#include <algorithm>
#include <cmath>
#include <cstdio>
double Iclosed(double z,double b,double a){return std::sqrt(2*b)/3*std::exp(std::lgamma(.5)+std::lgamma(a-.5)-std::lgamma(a))*std::pow(1+z/b,.5-a);}
double Iquad(double z,double b,double a){
  int nt=4000,nu=4000; double s=0;
  for(int i=0;i<nt;i++){double t=(i+.5)/nt; double in=0;
    for(int j=0;j<nu;j++){double u=-M_PI/2+(j+.5)*M_PI/nu; double y=std::tan(u); double J=1/(std::cos(u)*std::cos(u));
      in+=std::pow(1+(z+y*y/(2*t))/b,-a)*J*M_PI/nu;}
    s+=in/nt;}
  return s/2;}
double ratio(double n,double K,double z,double b,double a,double&lam){
  lam=n*std::sqrt(n*K)*std::pow(K,-a);
  double thr=z*K+std::log1p(-std::exp(-z*K)), // = log(e^{zK}-1) without overflow
         R=std::sqrt(n*K), tot=0;
  int nt=4000; double dt=n/nt;
  for(int j=0;j<nt;j++){
    long i=std::lround((j+.5)*dt); if(i<1)i=1;
    long xmax=std::min<long>(i,(long)(12*R)+2);
    long step=2*std::max<long>(1,xmax/20000);
    for(long x=i%2;x<=xmax;x+=step){
      double lp=std::lgamma(i+1.)-std::lgamma((i+x)/2.+1)-std::lgamma((i-x)/2.+1)-i*std::log(2.);
      double A=thr-lp, need=K+(A+std::log1p(std::exp(-A)))/b;
      double mult=(x==0?1.:2.)*(step==2?1.:step/2.);
      tot+=dt*mult*std::pow(need,-a);
    }
  }
  return tot/lam;}
int main(){
  double P[4][3]={{1,2,6},{.3,.5,5.2},{3,1,9},{1,1,1.2}};
  for(auto&p:P) printf("z=%g beta=%g alpha=%g closed=%.10g quad=%.10g\n",p[0],p[1],p[2],Iclosed(p[0],p[1],p[2]),Iquad(p[0],p[1],p[2]));
  double I=Iclosed(1,2,6); printf("I(1;beta=2,alpha=6)=%.12g\n",I);
  double Ks[]={5.0396842,8,12.699208,20.158737,50,100,200,400,1000};
  for(double K:Ks){double n=std::round(K*K*K),lam; double r=ratio(n,K,1,2,6,lam);
    // first-order prediction: needed level shifted by (1/2)log(pi n t/2)/beta ~ use t-average crude
    printf("K=%.4g n=%.0f lambda=%.3e ratio=%.6f ratio/I=%.4f log(n)/K=%.3f\n",K,n,lam,r,r/I,std::log(n)/K);}
}
