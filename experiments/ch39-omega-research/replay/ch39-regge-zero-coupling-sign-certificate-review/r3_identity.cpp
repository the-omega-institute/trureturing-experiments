// 独立核对 3：命题 10 的恒等式、归一化与 0<=X<=1（不用作者的任何代码）。
//   g++ -O2 -o r3 r3_identity.cpp && ./r3
#include "reader.h"
using namespace reader; typedef long double R;
static int bad=0; static void rep(bool ok,const char*fmt,double a=0,double b=0,double c=0){ printf(ok?"[ok]   ":"[BAD]  "); printf(fmt,a,b,c); printf("\n"); fflush(stdout); bad+=!ok; }
// 两个副本：PQ PR QR；A_i:P,Q,R；B_j:P,Q,R；A_iB_j。A_iP A_iR B_jP B_jQ 共用
struct Rep { R pq,pr,qr,aQ[2],bR[2],ab[2][2]; }; struct Sh { R aP[2],aR[2],bP[2],bQ[2]; };
static void cell(const Sh&s,const Rep&r,int i,int j,R*q){ q[PQ]=r.pq;q[PR]=r.pr;q[QR]=r.qr;q[PA]=s.aP[i];q[RA]=s.aR[i];q[QA]=r.aQ[i];q[PB]=s.bP[j];q[QB]=s.bQ[j];q[RB]=r.bR[j];q[AB]=r.ab[i][j]; }
int main(){ const R lam=1.5L; Rng g(777001);
  // (a) N_A、N_B 的闭式对数值积分；Lambda 对定义（逐点判断允许）；Lambda<=LambdaTilde
  double eN=0,eL=0,viol=0; int n=0, nTopCase=0; 
  while(n<4000){ R q[10]; for(int k=0;k<10;k++) q[k]=std::exp(0.35L*g.n()); R l; if(!logf4(q,lam,l)) continue; n++;
    One<R> a=lawQA(q),b=lawRB(q);
    for(int side=0;side<2;side++){ One<R>&o=side?b:a; int e=side?RB:QA; // 用 lamTilde2 的定义直接积分
      const int N=4000; R s=0,q2[10]; std::copy(q,q+10,q2); R lo=o.x0,hi=o.x1,h=(hi-lo)/N; 
      // Simpson，在折点 M 处分段
      auto F=[&](R x){ q2[e]=x; return lamTilde2(q2); };
      auto simp=[&](R x0,R x1){ int m=400; R hh=(x1-x0)/m,t=F(x0)+F(x1); for(int i=1;i<m;i++) t+=F(x0+i*hh)*(i%2?4:2); return t*hh/3; };
      (void)s;(void)h; R I=(o.M>lo&&o.M<hi)? simp(lo,o.M)+simp(o.M,hi): simp(lo,hi);
      eN=std::max(eN,(double)std::fabs(I/o.mass-1)); 
      if(F(lo-1e-6L*(hi-lo))>0||F(hi+1e-6L*(hi-lo))>0) viol++; }
    Iv<R> iv=abInterval(q); R q2[10]; std::copy(q,q+10,q2); R d=1e-9L*(iv.hi-iv.lo); R tmp;
    q2[AB]=iv.lo+d; bool i1=logf4(q2,lam,tmp); q2[AB]=iv.hi-d; bool i2=logf4(q2,lam,tmp); q2[AB]=iv.lo-d; bool o1=logf4(q2,lam,tmp); q2[AB]=iv.hi+d; bool o2=logf4(q2,lam,tmp);
    if(!(i1&&i2&&!o1&&!o2)) eL++; if(iv.hi-iv.lo>std::sqrt(lamTilde2(q))*(1+1e-15L)) viol++; if(!(q[AB]>=iv.lo&&q[AB]<=iv.hi)) eL++;
    R Q9=0; for(int k=0;k<9;k++)Q9=std::max(Q9,q[k]); if(iv.hi>Q9) nTopCase++; }
  rep(eN<1e-9,"N_A, N_B 闭式对 Simpson 积分，最大相对差 %.1e",eN); rep(viol==0,"Lambda<=LambdaTilde，且积分区间外 LambdaTilde=0：违例 %g",viol);
  rep(eL==0,"q_AB 允许区间的两端逐点核对（内侧允许、外侧不允许）：违例 %g；其中 %g 点右端由 x^4 决定",eL,nTopCase);
  // (b) 从任意提议出发建一个三十维点，检验 prod t_ij=(prod f)^4 与 X<=1
  double worst=0,Xmax=0; long tried=0,made=0,failed=0;
  while(made<20000&&tried<200000000){ tried++; Sh s; Rep r[2]; R z[2][10]; bool ok=true; R tmp;
    for(int c=0;c<2&&ok;c++){ for(int k=0;k<10;k++) z[c][k]=std::exp(0.25L*g.n()); ok=logf4(z[c],lam,tmp); if(!ok) break; }
    if(!ok) continue;
    // 第一个样本给副本 0 的 (A1,B1)，第二个给副本 1 的 (A2,B2)
    for(int c=0;c<2;c++){ R*q=z[c]; r[c].pq=q[PQ]; r[c].pr=q[PR]; r[c].qr=q[QR]; s.aP[c]=q[PA]; s.aR[c]=q[RA]; s.bP[c]=q[PB]; s.bQ[c]=q[QB]; r[c].aQ[c]=q[QA]; r[c].bR[c]=q[RB]; r[c].ab[c][c]=q[AB]; }
    for(int c=0;c<2&&ok;c++){ int i=c,j=c,i2=1-c,j2=1-c; R q[10];
      cell(s,r[c],i2,j,q); q[QA]=0;q[AB]=0; One<R> a=lawQA(q); if(!a.ok){ok=false;break;} r[c].aQ[i2]=a.draw(g.u());
      cell(s,r[c],i,j2,q); q[RB]=0;q[AB]=0; One<R> b=lawRB(q); if(!b.ok){ok=false;break;} r[c].bR[j2]=b.draw(g.u());
      int ab[3][2]={{i,j2},{i2,j},{i2,j2}}; for(auto&x:ab){ cell(s,r[c],x[0],x[1],q); q[AB]=0; Iv<R> iv=abInterval(q); if(!(iv.hi>iv.lo)){ok=false;break;} r[c].ab[x[0]][x[1]]=iv.lo+(iv.hi-iv.lo)*g.u(); } }
    if(!ok){ failed++; continue; } made++;
    // f、Lambda、LambdaTilde^2、gamma
    R lf4[2][2][2],lL[2][2][2],lgA[2][2][2],lgB[2][2][2],lw[2][2][2]; bool all=true;
    for(int c=0;c<2;c++)for(int i=0;i<2;i++)for(int j=0;j<2;j++){ R q[10]; cell(s,r[c],i,j,q); if(!logf4(q,lam,lf4[c][i][j])){all=false;continue;}
      Iv<R> iv=abInterval(q); lL[c][i][j]=std::log(iv.hi-iv.lo); R l2=std::log(lamTilde2(q)); lgA[c][i][j]=l2-std::log(lawQA(q).mass); lgB[c][i][j]=l2-std::log(lawRB(q).mass);
      if(!logw0(q,lam,lw[c][i][j])) all=false; }
    if(!all){ bad++; printf("[BAD]  补齐后的点不允许\n"); break; }
    R sumlogt=0,lt[2][2]; for(int i=0;i<2;i++)for(int j=0;j<2;j++){ R v=0; for(int c=0;c<2;c++){ int a=c?1-i:i,b=c?1-j:j,a2=1-a,b2=1-b;
        v+=lw[c][a][b]+lgA[c][a2][b]+lgB[c][a][b2]-lL[c][a][b2]-lL[c][a2][b]-lL[c][a2][b2]; } lt[i][j]=v; sumlogt+=v; }
    R lp=0; for(int c=0;c<2;c++)for(int i=0;i<2;i++)for(int j=0;j<2;j++) lp+=lf4[c][i][j]; // = 4 log prod f
    worst=std::max(worst,(double)std::fabs(sumlogt-lp)); R m=std::max({lt[0][0],lt[0][1],lt[1][0],lt[1][1]}),e=0; for(auto&x:lt)for(R y:x)e+=std::exp(y-m);
    R lX=lp/4-(m+std::log(e/4)); Xmax=std::max(Xmax,(double)std::exp(lX)); }
  rep(made==20000&&worst<1e-12,"恒等式 prod_ij t_ij=(prod_8 f)^4：%g 个随机三十维点，最大 |差| %.1e",(double)made,worst); rep(Xmax<=1+1e-12,"0<=X<=1：最大 X = %.6f；补齐失败（取 X=0）的次数 %g",Xmax,(double)failed);
  printf(bad?"RESULT: FAILED\n":"RESULT: as stated\n"); return bad>0; }
