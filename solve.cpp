#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
constexpr double pi=M_PI;
double sq(double x){return x*x;}

int main(int argc,char**argv){
 int id=atoi(argv[1]),t=atoi(argv[2]);bool test=argc>4;
 int n=test?8:2048;vector<string> rows(n);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<n;i++){
  mt19937_64 gen(((uint64_t)id<<32)+((uint64_t)t<<24)+i);
  uniform_real_distribution<double> uni; normal_distribution<double> norm;
  auto U=[&](){return uni(gen);};auto G=[&](){return norm(gen);};
  ostringstream s;s<<setprecision(11)<<'[';int col=0;
  auto put=[&](double a){if(col++)s<<',';s<<a;};

 double u=U(),v=U(),a=0,b=0,c=0,d=0,z=t+.5;int N=test?128:16384;
 if(id==2013||id==8504){
 double h=id==2013?.55+.4*u:2*u/z,W=6+10*v;
 auto F=[&](double g,double q,double delta){double S=0;int l=test?40:512;
 auto av=[&](double E){if(q<1e-10)return max(delta,E);
 auto H=[&](double x){return x*E+copysign(.5*sq(max(0.,abs(x)-E)),x);};
 return (H(delta+q)-H(delta-q))/(2*q);};
 for(int j=0;j<l;j++){double x=W*(j+.5)/l;S+=av(x)-av(hypot(g,x));}
 return 2*W*S/l+g*g*asinh(W);};
 int m=test?8:64;for(int j=1;j<=m;j++){double g=1.2*j/m;
 if(id==8504){double f=F(g,0,0),k=f+2*F(g,0,h);if(f<b)b=f;if(k<c)c=k,a=g;}
 else for(int k=0;k<=m/2;k++){double q=k*2.4/m,f=F(g,q,h);if(f<c)c=f,a=g,b=q;}}
 if(id==2013){double eps=.01*z;d=2*(F(1,eps,h)-F(1,0,h))/sq(eps);}
 else d=c<b?3:b<0?1:0;
 }else{
 double prev=0,prev2=0;if(id==1018)b=1,c=1;
 for(int j=0;j<N;j++){double x=(j+.5)/N;
 if(id==1018){double y=.12+.3*x+u*exp(-sq((x-v)/(.05+.08*z))),L=log(3.)/N;a+=b*exp(x*log(3.)+.5*L/y)*L;b*=exp(L/y);c=min(c,y);d=max(d,y);}
 if(id==4776){double y=2*x-1,f=1+z*(1-y),V=1+y,A=1.61*(3-y);a+=(V+A)/N;b+=(V/sq(1+(2*u-.8)/f)+A/sq(1+(2*v-.8)/f))/N;}
 if(id==5330){double y=1+exp(-sq((x-.3)/(.03+.045*z)))+v*exp(-sq((x-.3-.5*u)/(.03+.045*z)));
 if(j>1&&prev>prev2&&prev>=y)a++;if(y>b)b=y,c=x;prev2=prev;prev=y;}}
 if(id==4776)c=b/a,d=a/b;if(id==5330)d=1/b;}
 for(double x:{u,v,z,a,b,c,d})put(x);
  rows[i]=s.str()+"]";
 }
 ofstream f(argv[3]);f<<R"({"pc":)"<<id<<R"(,"task":)"<<t<<R"(,"columns":["u","v","scan","out1","out2","out3","out4"],"rows":[)";
 for(int i=0;i<n;i++)f<<(i?",":"")<<rows[i];f<<"]}\n";
}
