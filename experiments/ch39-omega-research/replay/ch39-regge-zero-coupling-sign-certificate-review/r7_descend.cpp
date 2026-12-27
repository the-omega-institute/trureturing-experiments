// 独立核对 7：把给定的锥内点从根盒沿作者的剖分（作者的头文件，同样的编译选项）一路走到叶子。
//   ./r7 points.f64(我的边次序) 点数上限 每叶附加随机点数 top35s.bin 标签 [boundary]
// 检查：点从不离开盒、盒从不被判“不碰锥”、经过的顶层盒在正式清单里、叶上三条不等式（用 mine.cpp 的函数）对该点和叶内随机点都成立。
#include "auth/cert3/dfs.h"
#include <unordered_set>
extern "C" int mine_eval(const double*,double*); extern "C" double mine_chi(const double*);
static const int MAPA[10]={5,6,0,4,9,2,7,3,8,1}; // mine[k]=author[MAPA[k]]
static uint64_t hbox(const Box&B){ uint64_t h=1469598103934665603ULL; const unsigned char*c=(const unsigned char*)&B; for(size_t i=0;i<sizeof(Box);i++){ h^=c[i]; h*=1099511628211ULL; } return h; }
// 坐标取整到 1e-7 之后的散列：用来认出只差末位舍入的同一个盒
static uint64_t hround(const Box&B){ uint64_t h=1469598103934665603ULL; const double*c=(const double*)&B; for(int i=0;i<20;i++){ h^=uint64_t(std::llround(c[i]*1e7+.1234567)); h*=1099511628211ULL; h^=h>>29; } return h; }
static bool inside(const Box&B,const double*p){ for(int k=0;k<10;k++) if(k!=5&&!(p[k]>=B.lo[k]&&p[k]<=B.hi[k])) return false; return true; }
struct Win{ double L0,L1,ext,val; bool nanrho; };
// Nsup 的插桩副本：同一算式，另外报告窗口
static Win NsupI(const Fr&f,const Box&B,int which,double r2o,double Q8,double t){ Win W{0,0,0,0,false}; int iP=which?4:0,iS=which?7:3; double dP=.5*(B.lo[iP]+B.hi[iP]),dS=.5*(B.lo[iS]+B.hi[iS]); Ax A=which?axB(f,dP,dS):axA(f,dP,dS); W.nanrho=!(A.rho2>1e-12); if(W.nanrho) return W; double rs=std::sqrt(A.rho2*(which?f.s2B:f.s2A)); const int n=24; double ext=1.2; for(int tr=0;tr<12;tr++,ext*=1.15){ double L0=mx(A.c-2*rs*ext,0),L1=A.c+2*rs*ext,w=(L1-L0)/n; double S=0; bool edge=false; for(int j=0;j<n;j++){ double l=L0+j*w,u=l+w,mi=.5*(l+u); Lam La=which?foot(f,dP,dS,mi):foot(f,dP,mi,dS); double h=which?hsup(La,B,B.lo[iP],B.hi[iP],B.lo[iS],B.hi[iS],l,u):hsup(La,B,B.lo[iP],B.hi[iP],l,u,B.lo[iS],B.hi[iS]); double Q=mx(Q8,l),y=16*r2o*h-Q*Q*Q*Q/t; if(y>0) S+=y*w; if((j==0&&L0>0&&h>0)||(j==n-1&&(y>0||L1<A.c))) edge=true; } W.L0=L0; W.L1=L1; W.ext=ext; if(!edge){ W.val=S; return W; } } W.val=1e300; return W; }
int main(int argc,char**argv){ double lam=1.5,nu=24,tau=450,hl=.25; FILE*f=fopen(argv[1],"rb"); long maxn=atol(argv[2]); int extra=atoi(argv[3]); bool bnd=argc>6; std::unordered_set<uint64_t> S,Sr; long notexact=0; { FILE*g=fopen(argv[4],"rb"); Box B; while(fread(&B,sizeof B,1,g)==1) { S.insert(hbox(B)); Sr.insert(hround(B)); } fclose(g); }
  Rng R(777); long n=0,refl=0,lostTop=0,lostShr=0,lostLeaf=0,outb=0,notin=0,undef=0,v1=0,v2=0,v3=0,nl=0,rn=0,rcone=0,nanrho=0,winbad=0,mism=0,mode1=0,depthTot=0; double m1=-1e300,m2=-1e300,m3=-1e300,gapw=1e300,sm1=0,sm2=0,sm3=0; double qq[10]; double maxmass=0;
  while(n<maxn&&fread(qq,8,10,f)==10){ if(bnd){ // 沿随机方向走到锥的边界（对数坐标二分），退回相对 1e-9
      double d[10],q2[10]; for(double&x:d) x=R.n(); double a=0,b=1; for(int it=0;it<60;it++){ for(int k=0;k<10;k++) q2[k]=qq[k]*std::exp(b*d[k]); if(mine_chi(q2)<1./16) break; b*=2; } for(int it=0;it<200;it++){ double m=.5*(a+b); for(int k=0;k<10;k++) q2[k]=qq[k]*std::exp(m*d[k]); (mine_chi(q2)>=1./16?a:b)=m; } a-=1e-9; for(int k=0;k<10;k++) qq[k]*=std::exp(a*d[k]); if(!(mine_chi(qq)>=1./16)) continue; }
    double p[10]; for(int k=0;k<10;k++) p[MAPA[k]]=qq[k]; if(p[6]>p[5]){ refl++; std::swap(p[5],p[6]); std::swap(p[0],p[4]); std::swap(p[2],p[8]); std::swap(p[7],p[3]); } double s0=p[5]; for(double&x:p) x/=s0; p[5]=1; n++;
    Box B=root(); bool dead=false; if(!inside(B,p)){ outb++; continue; } int dep=0;
    for(;;){ if(!shrink(B,3)){ lostTop++; dead=true; break; } if(!inside(B,p)){ outb++; dead=true; break; } if(width(B)<=.35) break; Box a,b; int k=splitdim(B); halves(B,k,a,b); B=p[k]<=a.hi[k]?a:b; dep++; }
    if(dead){ if(lostTop+outb<5){ printf("LOST(top)"); for(double x:p) printf(" %.17g",x); printf("\n"); } continue; } if(!S.count(hbox(B))) notexact++; if(!Sr.count(hround(B))) notin++;
    for(;;){ if(!shrink(B,1)){ lostShr++; dead=true; break; } if(!inside(B,p)){ outb++; dead=true; break; } double w=width(B); if(w<=hl){ Leaf e;
          { Fr fr; if(frame(.5*(B.lo[5]+B.hi[5]),.5*(B.lo[6]+B.hi[6]),.5*(B.lo[9]+B.hi[9]),fr)){ double t=tsup(B),Q8A=0,Q8B=0; double c[10]; for(int k=0;k<10;k++){ c[k]=.5*(B.lo[k]+B.hi[k]); if(k!=1){ if(k!=2) Q8A=mx(Q8A,B.lo[k]); if(k!=8) Q8B=mx(Q8B,B.lo[k]); } } Lam LA=foot(fr,c[0],c[2],c[3]),LB=foot(fr,c[4],c[7],c[8]); double rA=hsup(LA,B,B.lo[0],B.hi[0],B.lo[2],B.hi[2],B.lo[3],B.hi[3]),rB=hsup(LB,B,B.lo[4],B.hi[4],B.lo[7],B.hi[7],B.lo[8],B.hi[8]); if(rA>0&&rB>0) for(int wh=0;wh<2;wh++){ Win W=NsupI(fr,B,wh,wh?rA:rB,wh?Q8B:Q8A,t); if(W.nanrho){ nanrho++; continue; } double v=Nsup(fr,B,wh,wh?rA:rB,wh?Q8B:Q8A,t); if(std::fabs(v-W.val)>1e-9*std::fabs(v)) mism++; int il=wh?8:2; double gl=W.L0>0?B.lo[il]-W.L0:1e9,gr=W.L1-B.hi[il]; double gp=std::min(gl,gr); gapw=std::min(gapw,gp); if(!(gp>=0)) winbad++; } } }
          if(!leaf(B,lam,e)){ lostLeaf++; dead=true; break; }
          if(!e.fail&&nu*e.mass<=tau){ nl++; mode1+=e.mode; maxmass=mx(maxmass,e.mass); double s2=0; int nd=e.mode?9:8; for(int k=0;k<nd;k++) s2+=sq(e.g[E9[k]]*e.w[E9[k]]); double sig=e.sp+24*lam*lam*s2;
            for(int j=0;j<=extra;j++){ double x[10],mq[10],o[10]; if(j==0) std::memcpy(x,p,80); else { rn++; double cr=R.u(); for(int k=0;k<10;k++){ double u=R.u(); if(cr<.5) u=R.u()<.5?0:(R.u()<.5?1:u); x[k]=B.lo[k]+u*(B.hi[k]-B.lo[k]); } x[5]=1; if(!(x[6]<=1)) continue; } for(int k=0;k<10;k++) mq[k]=x[MAPA[k]]; int c=mine_eval(mq,o); if(c==0){ if(j==0) undef++; continue; } if(c<0){ undef++; continue; } if(j) rcone++;
              double r1=o[0]+3*o[1]-2*o[2]-(e.lN+(e.mode?std::log(e.phi/e.w[1]):-o[1])),r2=sig-o[3],lin=e.a; for(int k=0;k<nd;k++) lin+=e.g[E9[k]]*(x[E9[k]]-e.c[E9[k]]); double r3=o[4]-lin; m1=mx(m1,r1); m2=mx(m2,r2); m3=mx(m3,r3); if(j==0){ sm1+=r1; sm2+=r2/sig; sm3+=r3; } if(r1>1e-9) v1++; if(r2>1e-9*sig) v2++; if(r3>1e-9) v3++; }
            break; } }
      Box a,b; int k=splitdim(B); halves(B,k,a,b); B=p[k]<=a.hi[k]?a:b; dep++; }
    if(dead&&lostShr+lostLeaf+outb<5){ printf("LOST(sub)"); for(double x:p) printf(" %.17g",x); printf("\n"); } depthTot+=dep; }
  printf("[%s] 点 %ld（反射 %ld），平均深度 %.1f；丢失：顶层 %ld，次层 shrink %ld，leaf %ld，离开盒 %ld；顶层盒不在正式清单 %ld（只差末位舍入的 %ld）；到达叶子 %ld（mode1 %ld）\n",argv[5],n,refl,double(depthTot)/n,lostTop,lostShr,lostLeaf,outb,notin,notexact-notin,nl,mode1);
  printf("   叶内附加随机点 %ld，其中在锥内 %ld；无定义 %ld；违例 r1 %ld r2 %ld r3 %ld；最大 r1 %.4f，最大 sig-sqrtD %.3e，最大 F-l %.3e；走到的点平均 r1 %.3f r2/sig %.3f r3 %.4f\n",rn,rcone,undef,v1,v2,v3,m1,m2,m3,sm1/std::max(nl,1L),sm2/std::max(nl,1L),sm3/std::max(nl,1L));
  printf("   Nsup：中心三角形退化 %ld 次，插桩副本与原函数不符 %ld 次，[lo,hi] 不在窗口 [L0,L1] 内 %ld 次，最小余量 %.4f\n",nanrho,mism,winbad,gapw);
  bool bad=lostTop||lostShr||lostLeaf||outb||notin||undef||v1||v2||v3||mism||nl!=n; printf(bad?"RESULT: FAILED\n":"RESULT: as stated\n"); return bad; }
