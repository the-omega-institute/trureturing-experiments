// 独立核对 5：用我自己的补齐代码与随机数重估 E X；从汇总数据重算 6.6 节的两个置信上界。
//   ./r5 base_points.f64 xbar.f64 重数
#include "reader_pairs.h"
using namespace reader;
static const int MAPA[10]={5,6,0,4,9,2,7,3,8,1};
int main(int argc,char**argv){ int bad=0; int m=argc>3?atoi(argv[3]):4; FILE*f=fopen(argv[1],"rb"); std::vector<double> S; double a[10]; while(fread(a,8,10,f)==10) for(int k=0;k<10;k++) S.push_back(a[MAPA[k]]); fclose(f); long A=S.size()/10;
  Rng g(20270101202ULL); for(long i=0;i<A;i++) if(g.u()<.5) reflect(&S[10*i]);
  std::vector<long> id(A); for(long i=0;i<A;i++) id[i]=i; for(long i=A-1;i>0;i--){ long j=long(g.u()*(i+1)); std::swap(id[i],id[j]); }
  long N=A/2; std::vector<double> X(N); double s=0,s2=0,mx=0,big=0; long zero=0; for(long i=0;i<N;i++){ double x=0; for(int k=0;k<m;k++){ double y=fillX<double>(&S[10*id[2*i]],&S[10*id[2*i+1]],1.5,g); mx=std::max(mx,y); zero+=!(y>0); x+=y/m; } X[i]=x; s+=x; s2+=x*x; big=std::max(big,x); }
  double mu=s/N,se=std::sqrt((s2/N-mu*mu)/N); printf("我的配对：对数 %ld，每对 %d 次补齐，E X = %.4e +- %.1e，单次最大 X = %.4f，补齐失败比例 %.3f\n",N,m,mu,se,mx,double(zero)/(double(N)*m));
  if(mx>1+1e-9) bad=1;
  auto up=[&](const std::vector<double>&Y,long double L){ long double l=0,h=1; for(int it=0;it<100;it++){ long double b=(l+h)/2,t=0; for(double x:Y) t+=std::log1p(b-(long double)x); (t>=L?h:l)=b; } return (double)h; };
  const long double L=std::log(1/5e-11L);
  // 作者的 xbar
  std::vector<double> Y; f=fopen(argv[2],"rb"); double x; while(fread(&x,8,1,f)==1) Y.push_back(x); fclose(f); double t=0,t2=0,mxY=0,mnY=1; for(double y:Y){t+=y;t2+=y*y;mxY=std::max(mxY,y);mnY=std::min(mnY,y);} t/=Y.size(); double seY=std::sqrt((t2/Y.size()-t*t)/Y.size());
  printf("作者的 xbar：%zu 个，值域 [%.3g, %.4f]，均值 %.5e +- %.1e；两次之差/合并标准误 = %.2f\n",Y.size(),mnY,mxY,t,seY,(mu-t)/std::hypot(se,seY));
  long double lo=A,hi=2.0L*A; for(int i=0;i<200;i++){ long double b=(lo+hi)/2; (-b+A+A*std::log(b/A)<=-L?hi:lo)=b; }
  double lB=std::log(2*hi/24),h1=up(Y,L),h2=up(X,L); printf("A = %ld：log B0 估计 %.4f，上界 %.5f（nu=24, eps=5e-11）\n",A,std::log(2.0*A/24),lB);
  printf("作者数据：log E X 估计 %.4f，上界 %.5f；log I 估计 %.4f，上界 %.5f；128 log I <= %.3f\n",std::log(t),std::log(h1),2*std::log(2.0*A/24)+std::log(t),2*lB+std::log(h1),128*(2*lB+std::log(h1)));
  printf("我的配对：log E X 上界 %.5f；128 log I <= %.3f\n",std::log(h2),128*(2*lB+std::log(h2)));
  if(std::fabs(128*(2*lB+std::log(h1))-1635.270)>0.01||std::fabs(mu-t)>4*std::hypot(se,seY)) bad=1; printf(bad?"RESULT: FAILED\n":"RESULT: as stated\n"); return bad; }
