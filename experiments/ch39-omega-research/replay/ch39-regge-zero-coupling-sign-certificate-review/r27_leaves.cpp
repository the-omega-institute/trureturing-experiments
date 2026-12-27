// 独立核对 27：作者存下的随机叶子 check/leaves.f64（每条 48 个数：lo[10] hi[10] a g[10] c[10] sp sigma mode phi lN mass slack）。
// 不调用作者的任何函数，只用存下的数与 mine.cpp 里自己的 N_A N_B、Lambda、sqrt D、F。对每个叶子查：
//   (1) log(N_A N_B)+3 log L-4 log Lt <= lN + (mode ? log(phi/w_AB) : -log L)   （锥内点上，爬山找最坏点）
//   (2) F <= a+sum g(p-c)  （整盒）；(3) sqrt D >= sigma （锥内点）；(4) sigma=sp+24 lam^2 sum (g w)^2；
//   (5) mass 等于闭式，且不小于对 s 的直接积分；(6) 随机 (p,s) 上整个密度之比。
//   ./r27 leaves.f64 种子 起点数
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
extern "C" int mine_eval(const double*,double*); extern "C" double mine_F(const double*); extern "C" double mine_sqrtD(const double*);
static const int MAPA[10]={5,6,0,4,9,2,7,3,8,1},E9[9]={6,9,0,3,4,7,2,8,1};
static void conv(const double*a,double*m){ for(int k=0;k<10;k++) m[k]=a[MAPA[k]]; }
static std::mt19937_64 G; static double U(){ return std::uniform_real_distribution<double>()(G); }
template<class Fn> static double climb(const double*lo,const double*hi,int starts,Fn f){ double best=-1e300; for(int s=0;s<starts;s++){ double u[10]; for(int k=0;k<10;k++) u[k]=s&1?(U()<.5?0:1):U(); auto g=[&](){ double y[10]; for(int k=0;k<10;k++) y[k]=lo[k]+u[k]*(hi[k]-lo[k]); y[5]=1; return f(y); }; double cur=g(); for(double st=.35;st>5e-4;st*=.5) for(int rep=0;rep<4;rep++){ bool im=false; for(int k:E9) for(int d=-1;d<=1;d+=2){ double o=u[k],n=std::min(1.,std::max(0.,o+d*st)); if(n==o) continue; u[k]=n; double v=g(); if(v>cur){ cur=v; im=true; } else u[k]=o; } if(!im) break; } best=std::max(best,cur); } return best; }
int main(int argc,char**argv){ FILE*f=fopen(argv[1],"rb"); std::vector<double> L; double b[48]; while(fread(b,8,48,f)==48) L.insert(L.end(),b,b+48); fclose(f); G.seed(strtoull(argv[2],0,10)); int ns=atoi(argv[3]); long n=L.size()/48,m1=0,found=0,pts=0,bad=0; const double lam=1.5; double M1=-1e300,M2=-1e300,M3=-1e300,d4=0,d5=0,lo5=1e300,hi5=-1e300,M6=-1e300,wide=0;
  for(long i=0;i<n;i++){ const double*r=&L[48*i],*lo=r,*hi=r+10,*g=r+21,*c=r+31; double a=r[20],sp=r[41],sg=r[42],phi=r[44],lN=r[45],mass=r[46]; int mode=int(r[43]),nd=mode?9:8; m1+=mode; double w[10]; for(int k=0;k<10;k++){ w[k]=hi[k]-lo[k]; if(k!=5) wide=std::max(wide,std::log(hi[k]/lo[k])*(k==1?.75:1)); }
    auto lin=[&](const double*y){ double s=a; for(int k=0;k<nd;k++) s+=g[E9[k]]*(y[E9[k]]-c[E9[k]]); return s; };
    auto r1=[&](const double*y){ double q[10],o[10]; conv(y,q); return mine_eval(q,o)==1?o[0]+3*o[1]-2*o[2]-(lN+(mode?std::log(phi/w[1]):-o[1])):-1e300; };
    double x1=climb(lo,hi,ns,r1); if(x1>-1e299){ found++; M1=std::max(M1,x1); }
    double x2=climb(lo,hi,ns,[&](const double*y){ double q[10]; conv(y,q); return mine_F(q)-lin(y); }); M2=std::max(M2,x2);
    double x3=climb(lo,hi,ns,[&](const double*y){ double q[10],o[10]; conv(y,q); return mine_eval(q,o)==1?sg-mine_sqrtD(q):-1e300; }); if(x3>-1e299) M3=std::max(M3,x3);
    double s2=0,lw=0; for(int k=0;k<nd;k++) s2+=g[E9[k]]*w[E9[k]]*g[E9[k]]*w[E9[k]]; for(int k=0;k<8;k++) lw+=std::log(w[E9[k]]); d4=std::max(d4,std::fabs(sg/(sp+24*lam*lam*s2)-1));
    double B=24*lam*a/std::sqrt(sp),m=(B+std::sqrt(B*B+112))/4,gm=14*std::log(m)-m*m+B*m,cl=lN+(mode?std::log(phi):0)+lw-7.5*std::log(sp)+.5*std::log(M_PI)+gm; d5=std::max(d5,std::fabs(std::log(mass)-cl));
    // 对 s 的直接积分：int s^14 e^{-sg s^2+24 lam s a} prod_k w_k sinh(x_k)/x_k ds，x_k=12 lam s |g_k w_k|
    { double top=std::sqrt(60/sp)+m/std::sqrt(sp),mx=-1e300; const int N=4000; std::vector<double> e(N); for(int j=0;j<N;j++){ double s=(j+.5)/N*top,z=14*std::log(s)-sg*s*s+24*lam*s*a; for(int k=0;k<nd;k++){ double x=12*lam*s*std::fabs(g[E9[k]]*w[E9[k]]); z+=x>1e-8?x+std::log(-std::expm1(-2*x)/(2*x)):0; } e[j]=z; mx=std::max(mx,z); } double S=0; for(double z:e) S+=std::exp(z-mx); double q=std::log(mass)-(lN+(mode?std::log(phi):0)+lw+mx+std::log(S*top/N)); lo5=std::min(lo5,q); hi5=std::max(hi5,q); }
    for(int t=0;t<200;t++){ double y[10]; for(int k=0;k<10;k++) y[k]=lo[k]+(U()<.25?double(U()<.5):U())*w[k]; y[5]=1; double z=r1(y); if(z<-1e299) continue; double q[10]; conv(y,q); double s=m/std::sqrt(sp)*(.3+1.6*U()),v=z-s*s*(mine_sqrtD(q)-sg)+24*lam*s*(mine_F(q)-lin(y)); pts++; bad+=v>1e-8; M6=std::max(M6,v); } }
  printf("叶子 %ld（mode1 %ld，爬山找到锥内点的 %ld），最大对数宽 %.4f\n",n,m1,found,wide);
  printf("  (1) 两个 N 与 Lambda 的包络：log 比值最大 %.4f\n  (2) F-(a+线性) 最大 %.3e\n  (3) 锥内点上 sigma-sqrt D 最大 %.3e\n  (4) sigma 与 sp 的关系式，相对差 %.1e\n  (5) log mass 与闭式差 %.1e；log(mass/对 s 的直接积分) 在 [%.2e, %.3f]\n  (6) 随机 (p,s) %ld 点：log(密度/包络) 最大 %.4f，违例 %ld\n",M1,M2,M3,d4,d5,lo5,hi5,pts,M6,bad);
  bool F=M1>1e-8||M2>1e-8||M3>1e-8||d4>1e-10||d5>1e-9||lo5<-1e-6||bad; puts(F?"RESULT: FAILED":"RESULT: as stated"); return F; }
