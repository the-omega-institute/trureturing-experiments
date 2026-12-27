// 读者自己的补齐与 X（只用 reader.h）。返回 X；补齐失败或任一单形不允许时 X=0。
#pragma once
#include "reader.h"
namespace reader {
template<class R> inline R fillX(const R*z0,const R*z1,R lam,Rng&g){ const R*z[2]={z0,z1};
  R aP[2],aR[2],bP[2],bQ[2]; R pq[2],pr[2],qr[2],aQ[2][2],bR[2][2],ab[2][2][2];
  for(int c=0;c<2;c++){ const R*q=z[c]; pq[c]=q[PQ];pr[c]=q[PR];qr[c]=q[QR]; aP[c]=q[PA];aR[c]=q[RA];bP[c]=q[PB];bQ[c]=q[QB]; aQ[c][c]=q[QA]; bR[c][c]=q[RB]; ab[c][c][c]=q[AB]; }
  auto cell=[&](int c,int i,int j,R*q){ q[PQ]=pq[c];q[PR]=pr[c];q[QR]=qr[c];q[PA]=aP[i];q[RA]=aR[i];q[QA]=aQ[c][i];q[PB]=bP[j];q[QB]=bQ[j];q[RB]=bR[c][j];q[AB]=ab[c][i][j]; };
  for(int c=0;c<2;c++)for(int i=0;i<2;i++){ if(i!=c){aQ[c][i]=0;bR[c][i]=0;} for(int j=0;j<2;j++) if(i!=c||j!=c) ab[c][i][j]=0; }
  for(int c=0;c<2;c++){ int o=1-c; R q[10];
    cell(c,o,c,q); One<R> a=lawQA(q); if(!a.ok) return 0; aQ[c][o]=a.draw(g.u());
    cell(c,c,o,q); One<R> b=lawRB(q); if(!b.ok) return 0; bR[c][o]=b.draw(g.u());
    int w[3][2]={{c,o},{o,c},{o,o}}; for(auto&x:w){ cell(c,x[0],x[1],q); Iv<R> iv=abInterval(q); if(!(iv.hi>iv.lo)) return 0; ab[c][x[0]][x[1]]=iv.lo+(iv.hi-iv.lo)*R(g.u()); } }
  R lf[2][2][2],lL[2][2][2],gA[2][2][2],gB[2][2][2],lw[2][2][2],lp=0;
  for(int c=0;c<2;c++)for(int i=0;i<2;i++)for(int j=0;j<2;j++){ R q[10]; cell(c,i,j,q); if(!logf4(q,lam,lf[c][i][j])) return 0; lp+=lf[c][i][j]/4;
    Iv<R> iv=abInterval(q); if(!(iv.hi>iv.lo)) return 0; lL[c][i][j]=std::log(iv.hi-iv.lo); R l2=lamTilde2(q); One<R> a=lawQA(q),b=lawRB(q); if(!(l2>0)||!a.ok||!b.ok) return 0;
    gA[c][i][j]=std::log(l2/a.mass); gB[c][i][j]=std::log(l2/b.mass); lw[c][i][j]=lf[c][i][j]+3*lL[c][i][j]-gA[c][i][j]-gB[c][i][j]; }
  R lt[4],m=-1e300; for(int k=0;k<4;k++){ int i=k&1,j=k>>1; lt[k]=0; for(int c=0;c<2;c++){ int a=c?1-i:i,b=c?1-j:j; lt[k]+=lw[c][a][b]+gA[c][1-a][b]+gB[c][a][1-b]-lL[c][a][1-b]-lL[c][1-a][b]-lL[c][1-a][1-b]; } m=std::max(m,lt[k]); }
  R s=0; for(R x:lt) s+=std::exp(x-m); return std::exp(lp-m)/(s/4); }
inline void reflect(double*q){ std::swap(q[PQ],q[PR]); std::swap(q[PA],q[PB]); std::swap(q[QA],q[RB]); std::swap(q[QB],q[RA]); }
}
