// 读者自己的密度函数，从定义出发（没有看作者的 C++）。模板参数 R 可取 double / long double。
// 顶点 P,Q,R,A,B = 0..4；边次序 PQ PR PA PB QR QA QB RA RB AB = 0..9（字典序）。
#pragma once
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
namespace reader {
enum { PQ, PR, PA, PB, QR, QA, QB, RA, RB, AB };
static const int EI[5][5] = {{-1,0,1,2,3},{0,-1,4,5,6},{1,4,-1,7,8},{2,5,7,-1,9},{3,6,8,9,-1}};
// 三角形 (i,j,k)、外侧两点 (y,z)、价数：含一条短边 4，含两条 6
static const int TR[10][6] = {
 {0,1,2,3,4,4},{0,1,3,2,4,4},{0,1,4,2,3,6},{0,2,3,1,4,6},{0,2,4,1,3,4},
 {0,3,4,1,2,6},{1,2,3,0,4,6},{1,2,4,0,3,6},{1,3,4,0,2,4},{2,3,4,0,1,4}};

template<class R> struct Geo { R D; bool pd; R F; };

template<class R> inline void gram(const R*q, R G[4][4]) {           // 原点 P，向量 Q,R,A,B
  for (int a=1;a<5;a++) for (int b=1;b<5;b++)
    G[a-1][b-1] = a==b ? q[EI[0][a]] : (q[EI[0][a]]+q[EI[0][b]]-q[EI[a][b]])/2;
}
template<class R> inline R det4(const R*q, bool&pd) {
  R G[4][4]; gram(q,G); R d=1; pd=true;
  for (int k=0;k<4;k++){ R p=G[k][k]; if(!(p>0)){pd=false; return R(-1);} d*=p;
    for(int i=k+1;i<4;i++){R f=G[i][k]/p; for(int j=k;j<4;j++)G[i][j]-=f*G[k][j];}}
  return d;
}
// F = sum_h A_h(2pi/n_h - theta_h)；二面角用投影法
template<class R> inline R Fval(const R*q) {
  const R PI=std::acos(R(-1)); R F=0;
  for (int h=0;h<10;h++){ const int*T=TR[h]; int o=T[0],u=T[1],v=T[2],y=T[3],z=T[4];
    auto ip=[&](int a,int b)->R{ return a==b? q[EI[o][a]] : (q[EI[o][a]]+q[EI[o][b]]-q[EI[a][b]])/2; };
    R a=ip(u,u),b=ip(v,v),c=ip(u,v),dd=a*b-c*c;
    R yu=ip(y,u),yv=ip(y,v),zu=ip(z,u),zv=ip(z,v);
    R yy=ip(y,y)-(b*yu*yu-2*c*yu*yv+a*yv*yv)/dd, zz=ip(z,z)-(b*zu*zu-2*c*zu*zv+a*zv*zv)/dd;
    R yz=ip(y,z)-(b*yu*zu-c*(yu*zv+yv*zu)+a*yv*zv)/dd;
    R cs=yz/std::sqrt(yy*zz); if(cs>1)cs=1; if(cs<-1)cs=-1;
    F+=std::sqrt(dd)/2*(2*PI/T[5]-std::acos(cs)); }
  return F;
}
template<class R> inline R tri4(R a,R b,R c){ R s=a+b-c; return a*b-s*s/4; }  // 4*面积^2，a、b 是夹边，c 是对边
// 顶点 X 到平面 PQR 的高平方；xP,xQ,xR 是 X 到 P,Q,R 的平方距离
template<class R> inline R h2plane(R pq,R pr,R qr,R xP,R xQ,R xR){
  R t=tri4(pq,pr,qr); R u=(xP+pq-xQ)/2, v=(xP+pr-xR)/2, c=(pq+pr-qr)/2;
  return xP-(pr*u*u-2*c*u*v+pq*v*v)/t;
}
template<class R> inline R p4(R x){ x*=x; return x*x; }

// q_AB 的允许区间：D(x)=t(ra2 rb2-(x-c0)^2/4) >= max(Q9,x)^4/16
template<class R> struct Iv { R lo,hi; };
template<class R> inline Iv<R> abInterval(const R*q) {
  R t=tri4(q[PQ],q[PR],q[QR]); Iv<R> e{0,-1}; if(!(t>0)) return e;
  R ra=h2plane(q[PQ],q[PR],q[QR],q[PA],q[QA],q[RA]), rb=h2plane(q[PQ],q[PR],q[QR],q[PB],q[QB],q[RB]);
  if(!(ra>0)||!(rb>0)) return e;
  R Q9=0; for(int k=0;k<9;k++) Q9=std::max(Q9,q[k]);
  // 面内投影差的平方：|a||-b|||^2，用 P 为原点
  R u1=(q[PA]+q[PQ]-q[QA])/2-(q[PB]+q[PQ]-q[QB])/2, u2=(q[PA]+q[PR]-q[RA])/2-(q[PB]+q[PR]-q[RB])/2, c=(q[PQ]+q[PR]-q[QR])/2;
  R c0=(q[PR]*u1*u1-2*c*u1*u2+q[PQ]*u2*u2)/t+ra+rb;
  R disc=ra*rb-p4(Q9)/(16*t); if(!(disc>0)) return e;
  R w=2*std::sqrt(disc), lo=c0-w, hi=c0+w;
  auto g=[&](R x){ return t*(ra*rb-(x-c0)*(x-c0)/4)-p4(x)/16; };
  if (hi<=Q9) return Iv<R>{lo,hi};
  if (lo<=Q9) { // 右端由 g(x)=0, x>Q9 决定；g 凹、g(Q9)>=0
    R a=Q9,b=hi; for(int i=0;i<200;i++){R m=(a+b)/2; if(m==a||m==b)break; (g(m)>=0?a:b)=m;} return Iv<R>{lo,a}; }
  // lo>Q9：先找 g 的最大点（g' = -t(x-c0)/2 - x^3/4 递减）
  { R a=lo,b=hi; for(int i=0;i<200;i++){R m=(a+b)/2; if(m==a||m==b)break; ((-t*(m-c0)/2-m*m*m/4)>0?a:b)=m;}
    R m0=(a+b)/2; if(!(g(m0)>0)) return e;
    R l1=lo,l2=m0; for(int i=0;i<200;i++){R m=(l1+l2)/2; if(m==l1||m==l2)break; (g(m)>=0?l2:l1)=m;}
    R h1=m0,h2=hi; for(int i=0;i<200;i++){R m=(h1+h2)/2; if(m==h1||m==h2)break; (g(m)>=0?h1:h2)=m;}
    return Iv<R>{l2,h1}; }
}
template<class R> inline R lamTilde2(const R*q){
  R t=tri4(q[PQ],q[PR],q[QR]); if(!(t>0)) return 0;
  R ra=h2plane(q[PQ],q[PR],q[QR],q[PA],q[QA],q[RA]), rb=h2plane(q[PQ],q[PR],q[QR],q[PB],q[QB],q[RB]);
  if(!(ra>0)||!(rb>0)) return 0;
  R Q9=0; for(int k=0;k<9;k++) Q9=std::max(Q9,q[k]);
  R v=16*ra*rb-p4(Q9)/t; return v>0?v:0;
}
// 一维律 p(x)=(K(h2-al(x-c)^2)-max(M,x)^4/t)_+；K=16*(另一点的高平方)
template<class R> struct One { R K,h2,al,c,M,t; R x0,x1,mass; bool ok;
  R val(R x)const{ R m=std::max(M,x); return K*(h2-al*(x-c)*(x-c))-p4(m)/t; }
  // 原函数（分段）
  R A1(R x)const{ return K*(h2*x-al*(x-c)*(x-c)*(x-c)/3)-p4(M)/t*x; }
  R A2(R x)const{ return K*(h2*x-al*(x-c)*(x-c)*(x-c)/3)-p4(x)*x/(5*t); }
  R cum(R x)const{ // int_{x0}^{x}
    if(x<=M) return A1(x)-A1(x0);
    if(x0>=M) return A2(x)-A2(x0);
    return (A1(M)-A1(x0))+(A2(x)-A2(M)); }
  void init(){ ok=false; mass=0; if(!(h2>0)||!(K>0)||!(al>0)) return;
    // val 是凹函数。最大点：x=c 若 c<=M，否则 -2K al (x-c)=4x^3/t
    R top; if(c<=M) top=c; else { R a=M,b=c; for(int i=0;i<200;i++){R m=(a+b)/2; if(m==a||m==b)break; ((-2*K*al*(m-c)-4*m*m*m/t)>0?a:b)=m;} top=(a+b)/2; }
    if(!(val(top)>0)) return;
    R w=std::sqrt(h2/al); // val<0 于 c±w
    R a=c-w,b=top; for(int i=0;i<300;i++){R m=(a+b)/2; if(m==a||m==b)break; (val(m)>0?b:a)=m;} x0=b;
    a=top;b=c+w; for(int i=0;i<300;i++){R m=(a+b)/2; if(m==a||m==b)break; (val(m)>0?a:b)=m;} x1=a;
    ok=x1>x0; mass=ok?cum(x1):R(0); }
  template<class U> R draw(U u)const{ R tg=R(u)*mass,a=x0,b=x1; for(int i=0;i<200;i++){R m=(a+b)/2; if(m==a||m==b)break; (cum(m)<tg?a:b)=m;} return (a+b)/2; }
};
// q_QA 的律（对侧顶点 B 固定）：四面体 PQRA，QA 的对边是 PR
template<class R> inline One<R> lawQA(const R*q){ One<R> o; R t=tri4(q[PQ],q[PR],q[QR]);
  R rb=h2plane(q[PQ],q[PR],q[QR],q[PB],q[QB],q[RB]); o.t=t; o.K=16*rb;
  R pr=q[PR]; R hA=tri4(q[PA],pr,q[RA])/pr, hQ=tri4(q[PQ],pr,q[QR])/pr;    // 到直线 PR 的距离平方
  R d=((q[PA]+pr-q[RA])-(q[PQ]+pr-q[QR]))/2; o.c=d*d/pr+hA+hQ; o.h2=hA; o.al=pr/(4*t);
  R M=0; for(int k: {PQ,PR,PA,PB,QR,QB,RA,RB}) M=std::max(M,q[k]); o.M=M; if(!(t>0)||!(rb>0)){o.ok=false;o.mass=0;return o;} o.init(); return o; }
// q_RB 的律（对侧顶点 A 固定）：四面体 PQRB，RB 的对边是 PQ
template<class R> inline One<R> lawRB(const R*q){ One<R> o; R t=tri4(q[PQ],q[PR],q[QR]);
  R ra=h2plane(q[PQ],q[PR],q[QR],q[PA],q[QA],q[RA]); o.t=t; o.K=16*ra;
  R pq=q[PQ]; R hB=tri4(q[PB],pq,q[QB])/pq, hR=tri4(q[PR],pq,q[QR])/pq;
  R d=((q[PB]+pq-q[QB])-(q[PR]+pq-q[QR]))/2; o.c=d*d/pq+hB+hR; o.h2=hB; o.al=pq/(4*t);
  R M=0; for(int k: {PQ,PR,PA,PB,QR,QA,QB,RA}) M=std::max(M,q[k]); o.M=M; if(!(t>0)||!(ra>0)){o.ok=false;o.mass=0;return o;} o.init(); return o; }

// log f^4 = -sqrt(D)+24 lambda F（f=W^6, W=1_C exp(-sqrt(D)/24+lambda F)）；不允许时返回 false
template<class R> inline bool logf4(const R*q,R lam,R&out){ for(int k=0;k<10;k++) if(!(q[k]>0)) return false;
  bool pd; R D=det4(q,pd); if(!pd) return false; R Q=0; for(int k=0;k<10;k++)Q=std::max(Q,q[k]);
  if(!(D>=p4(Q)/16)) return false; out=-std::sqrt(D)+24*lam*Fval(q); return true; }
template<class R> inline bool logw0(const R*q,R lam,R&out){ R l; if(!logf4(q,lam,l)) return false;
  Iv<R> iv=abInterval(q); R L=iv.hi-iv.lo, Lt2=lamTilde2(q); One<R> a=lawQA(q), b=lawRB(q);
  if(!(L>0)||!(Lt2>0)||!a.ok||!b.ok) return false;
  out=l+3*std::log(L)+std::log(a.mass)+std::log(b.mass)-2*std::log(Lt2); return true; }
struct Rng { uint64_t s[4]; static uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
  explicit Rng(uint64_t seed){ for(int i=0;i<4;i++){ seed+=0x9e3779b97f4a7c15ULL; uint64_t z=seed; z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL; z=(z^(z>>27))*0x94d049bb133111ebULL; s[i]=z^(z>>31);} }
  uint64_t next(){ uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45); return r; }
  double u(){ return ((next()>>11)+0.5)*(1.0/9007199254740992.0); }
  double n(){ return std::sqrt(-2*std::log(u()))*std::cos(6.283185307179586476925*u()); } };
}
