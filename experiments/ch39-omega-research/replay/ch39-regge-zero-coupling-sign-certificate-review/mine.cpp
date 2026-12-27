// 读者自己的点值函数，单独编译（不带 -ffast-math），供检验驱动调用。q 用我的边次序。
#include "reader.h"
using namespace reader;
extern "C" int mine_eval(const double*q,double*o){ // o: log(NA NB), log Lambda, log Lt^2, sqrt D, F, D/Q^4 ; 返回 0=不在锥内 1=全部有定义 -1=在锥内但某个量无定义
  bool pd; double D=det4(q,pd); if(!pd) return 0; double Q=0; for(int k=0;k<10;k++) Q=std::max(Q,q[k]); if(!(16*D>=p4(Q))) return 0;
  o[3]=std::sqrt(D); o[4]=Fval(q); o[5]=D/p4(Q); Iv<double> iv=abInterval(q); double L=iv.hi-iv.lo,Lt2=lamTilde2(q); One<double> a=lawQA(q),b=lawRB(q); o[1]=std::log(L); o[2]=std::log(Lt2); o[0]=std::log(a.mass)+std::log(b.mass); o[6]=a.x0; o[7]=a.x1; o[8]=b.x0; o[9]=b.x1; return (L>0&&Lt2>0&&a.ok&&b.ok)?1:-1; }
extern "C" double mine_chi(const double*q){ for(int k=0;k<10;k++) if(!(q[k]>0)) return -1; bool pd; double D=det4(q,pd); if(!pd) return -1; double Q=0; for(int k=0;k<10;k++) Q=std::max(Q,q[k]); return D/p4(Q); }
// ---- 盒与允许锥是否相交：凹函数 h(q)=D^{1/4}(q)-max(q)/2 在盒上的上确界。
// 任一正定点 m 处 D^{1/4}(q)<=grad(m).q（一次齐次的凹函数），于是 U(m)=max_{q in box}(grad(m).q-max(q)/2) 是上界；广义条件梯度法逐步改进 m。
static bool gradD4(const double*q,double*g,double&r){ double G[4][8]; double A[4][4]; gram(q,A); for(int i=0;i<4;i++)for(int j=0;j<4;j++){G[i][j]=A[i][j];G[i][4+j]=i==j;} double D=1; for(int k=0;k<4;k++){ double p=G[k][k]; if(!(p>0)) return false; D*=p; for(int j=0;j<8;j++) G[k][j]/=p; for(int i=0;i<4;i++) if(i!=k){ double f=G[i][k]; for(int j=0;j<8;j++) G[i][j]-=f*G[k][j]; } }
  r=std::sqrt(std::sqrt(D)); for(int a=1;a<5;a++){ double s=0; for(int b=1;b<5;b++) s+=G[a-1][4+b-1]; g[EI[0][a]]=.25*r*s; for(int b=a+1;b<5;b++) g[EI[a][b]]=-.25*r*G[a-1][4+b-1]; } return true; }
static double hval(const double*q){ bool pd; double D=det4(q,pd); if(!pd) return -1e300; double Q=0; for(int k=0;k<10;k++) Q=std::max(Q,q[k]); return std::sqrt(std::sqrt(D))-Q/2; }
extern "C" int mine_empty(const double*lo,const double*hi,int iters,double*Uo,double*Lo,double*arg){ double m[10],p[10],y[10],g[10],r; double U=1e300,L=-1e300; double c[10],s=0; for(int k=0;k<10;k++){ c[k]=(lo[k]+hi[k])/2; s+=c[k]/10; } bool inb=false; for(int t=0;t<=20;t++){ for(int k=0;k<10;k++) m[k]=c[k]+(s-c[k])*t/20.; if(gradD4(m,g,r)&&r*r*r*r>1e-4*p4(*std::max_element(m,m+10))){ inb=t==0; break; } }
  double vmin=0; for(int k=0;k<10;k++) vmin=std::max(vmin,lo[k]); int it=0; for(;it<iters;it++){ if(!gradD4(m,g,r)) break; if(inb){ double h=hval(m); if(h>L){ L=h; if(arg) for(int k=0;k<10;k++) arg[k]=m[k]; } }
    double best=-1e300; for(int c2=-1;c2<10;c2++){ double v=c2<0?vmin:hi[c2]; if(v<vmin) continue; double S=-v/2; for(int k=0;k<10;k++) S+=g[k]>0?g[k]*std::min(hi[k],v):g[k]*lo[k]; if(S>best){ best=S; for(int k=0;k<10;k++) p[k]=g[k]>0?std::min(hi[k],v):lo[k]; } } U=std::min(U,best); { double h=hval(p); if(h>L){ L=h; if(arg) for(int k=0;k<10;k++) arg[k]=p[k]; } } if(U<0||L>0) break;
    double a=0,b=1; auto f=[&](double t){ for(int k=0;k<10;k++) y[k]=m[k]+t*(p[k]-m[k]); return hval(y); }; for(int j=0;j<45;j++){ double t1=a+(b-a)*.382,t2=a+(b-a)*.618; if(f(t1)>f(t2)) b=t2; else a=t1; } double t=(a+b)/2; if(!(t>1e-15)) break; for(int k=0;k<10;k++) m[k]+=t*(p[k]-m[k]); if(t>1-1e-12) inb=true; }
  *Uo=U; *Lo=L; return it; }
extern "C" double mine_F(const double*q){ return Fval(q); }
extern "C" double mine_sqrtD(const double*q){ bool pd; double D=det4(q,pd); return pd?std::sqrt(D):-1; }
// -F_ee（长双精度中心差分），e 为我的边号，h 为步长
extern "C" double mine_mFee(const double*q,int e,double h){ long double x[10]; for(int k=0;k<10;k++) x[k]=q[k]; long double f0=Fval(x); x[e]=(long double)q[e]+h; long double f1=Fval(x); x[e]=(long double)q[e]-h; long double f2=Fval(x); return double(-(f1-2*f0+f2)/((long double)h*h)); }
// 引理 12 第 3 条：二面角 theta_h（h 用三角形的三个顶点记，顶点按我的次序）
extern "C" double mine_theta(const double*q,int h){ const int*T=TR[h]; int o=T[0],u=T[1],v=T[2],y=T[3],z=T[4]; auto ip=[&](int a,int b)->long double{ return a==b? (long double)q[EI[o][a]] : ((long double)q[EI[o][a]]+q[EI[o][b]]-q[EI[a][b]])/2; }; long double a=ip(u,u),b=ip(v,v),c=ip(u,v),dd=a*b-c*c,yu=ip(y,u),yv=ip(y,v),zu=ip(z,u),zv=ip(z,v); long double yy=ip(y,y)-(b*yu*yu-2*c*yu*yv+a*yv*yv)/dd,zz=ip(z,z)-(b*zu*zu-2*c*zu*zv+a*zv*zv)/dd,yz=ip(y,z)-(b*yu*zu-c*(yu*zv+yv*zu)+a*yv*zv)/dd; return double(std::acos(yz/std::sqrt(yy*zz))); }
// 在 q_PQ=1 的形状 p 处，w0 dq 化到 dp 的密度（尺度 s 已积分）：N_A N_B L^3 Lt^-4 int s^14 exp(-s^2 sqrtD+24 lam s F) ds
extern "C" double mine_shape(const double*q,double lam){ double o[10]; if(mine_eval(q,o)!=1) return 0; double a=o[3],b=24*lam*o[4],be=b/std::sqrt(a),m=(be+std::sqrt(be*be+112))/4,lo=std::max(0.,m-6),h=(m+6-lo)/150,S=0; for(int i=1;i<=150;i++){ double t=lo+i*h; S+=std::exp(14*std::log(t/m)-t*t+m*m+be*(t-m)); } return std::exp(o[0]+3*o[1]-2*o[2]+14*std::log(m)-m*m+be*m-7.5*std::log(a))*S*h; }
