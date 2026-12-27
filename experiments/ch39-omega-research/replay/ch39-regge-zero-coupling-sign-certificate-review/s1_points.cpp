// 检验点生成器（只用 reader.h）：差分进化 MCMC，许多独立起点。
//   ./s1 law nwalk burn nrec thin seed out     law=0：密度 w0*prod q（对数坐标） law=1：允许锥上对数坐标均匀（尺度用高斯固定）
// 输出每点 10 个双精度（我的边次序 PQ PR PA PB QR QA QB RA RB AB）
#include "reader.h"
#include <cstring>
using namespace reader;
static double lp(const double*x,int law){ double q[10],s=0; for(int k=0;k<10;k++){ q[k]=std::exp(x[k]); s+=x[k]; }
  if(law==0){ double w; if(!logw0<double>(q,1.5,w)) return -1e300; return w+s; }
  bool pd; double D=det4(q,pd); if(!pd) return -1e300; double Q=0; for(int k=0;k<10;k++)Q=std::max(Q,q[k]); if(!(16*D>=p4(Q))) return -1e300; double m=s/10; return -m*m*2; }
int main(int c,char**v){ int law=atoi(v[1]); long W=atol(v[2]),burn=atol(v[3]),rec=atol(v[4]),thin=atol(v[5]); Rng g(strtoull(v[6],0,10)); std::vector<double> X(10*W),L(W);
  for(long i=0;i<W;i++) for(;;){ double*x=&X[10*i]; double sc=0.1+0.5*g.u(),m=law?0:std::log(0.3+5*g.u()); for(int k=0;k<10;k++) x[k]=m+sc*g.n(); L[i]=lp(x,law); if(L[i]>-1e299) break; }
  FILE*o=fopen(v[7],"wb"); long acc=0,tot=0; double mean[10]={0}; long nrec=0;
  for(long t=0;t<burn+rec*thin;t++){ for(long i=0;i<W;i++){ long a,b; do a=long(g.u()*W); while(a==i); do b=long(g.u()*W); while(b==i||b==a); double y[10]; double r=g.u(),gm=r<.1?1.0:(r<.55?0.53:0.25); for(int k=0;k<10;k++) y[k]=X[10*i+k]+gm*(X[10*a+k]-X[10*b+k])+1e-4*g.n(); double l=lp(y,law); tot++; if(std::log(g.u())<l-L[i]){ std::memcpy(&X[10*i],y,80); L[i]=l; acc++; } }
    if(t>=burn&&(t-burn)%thin==thin-1){ for(long i=0;i<W;i++){ double q[10]; for(int k=0;k<10;k++){ q[k]=std::exp(X[10*i+k]); mean[k]+=X[10*i+k]; } fwrite(q,8,10,o); nrec++; } } }
  fclose(o); printf("law %d 记录 %ld 点，接受率 %.3f；对数边长均值",law,nrec,double(acc)/tot); for(double m:mean) printf(" %.4f",m/nrec); printf("\n"); }
