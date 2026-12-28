/* tribonacci-periodic-limit-gaps-second-reader-all-strings.c -- second reader (note tribonacci-periodic-limit-gaps.md, Section 6.4):
 * every string mu -> beta^{-4M} mu, |N(mu)| <= K, decided for ALL M >= 0 in 80-bit arithmetic with a running error bound (own derivation, own code).
 * Compile:  gcc -O2 ... -lm   (x87 long double, 64-bit mantissa; no -ffast-math)      Run:  PROGRAM < INPUT > OUTPUT
 * INPUT is written, and OUTPUT is read, by tribonacci-periodic-limit-gaps-second-reader-all-strings.py, which also settles the undecided strings.
 *
 * String: x0 odd integer vector, mu = x0.f in [beta^-4, 1), nu_M = (1 + beta^{-4M} mu)/2.  At level n = 4M + j
 *     S^n y_M = (1/2)(mu beta^{-4M} S^{4M+j} 1 - S^j x0),  so  D_j := (S^n y_M)_A = E_j - (1/2)(S^j x0)_A,  E_j = (1/2) mu beta^{-4M} T_{4M+j},
 * and e(D_j) = (-1)^{p_j} e(E_j), p_j = 1,0,0,1 for j = 0,1,2,3 mod 4 (S^4 = 1 mod 2).  E_{j+3} = E_{j+2}+E_{j+1}+E_j is kept in 128-bit fixed point for -32 <= j <= 41;
 * beyond that |D_j| < 1/2 and D_{j+2} = -(beta-1) D_{j+1} - D_j/beta (plane f.z = 0) in 80-bit floating point.
 * Averages (tribonacci_periodic_limit_gaps_second_reader_chat.py): Phi_A = (Phi_A'+Phi_B'+Phi_C')/beta, Phi_B = e(D_j) Phi_A'/beta, Phi_C = e(D_j) Phi_B'/beta; far end Phi = f +- (14,16,25)(|D_J|+|D_{J+1}|).
 * M = 0: |c| = |Phi_A - Phi_C| at j = 0.   1 <= M <= 16: h = min(M,2), n = M-h blocks G_i (Lemma 1) below level 4n:
 * (M = 1..16)  beta^{4n}|c| = | w1 Z_B + w2 Z_C |, (w1,w2) = (1,2) G_0 ... G_{n-1}, Z_a = Phi_a e(delta_a/2) , the common phase dropped.
 * M >= 17 together: E_j replaced by its limit (1/2) mu beta^j G_A; |T_n - G_A beta^n| <= 0.4 beta^{-n/2}, so the phase moves by at most 1.26 beta^{-6*17-j/2} (radians), added to its error.
 *     Z_B, Z_C at j = -8 (h = 2), then the blocks of Lemma 1; t = -Z_B/Z_C at j = -4h; X = 1.788 mu beta^{-4h}, sigma = 1.01 X^2; a zero for some M needs an even integer >= 2 in [t e^-sigma, t/(1-t sigma)] (Lemma 3).  h = 5, then 6, 7, 8.
 * stdin: constants, then "x y z" per string (mu = x + y/beta + z/beta^2 already in [beta^-4,1)).  stdout: one line per undecided string and a summary. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef unsigned __int128 u128; typedef __int128 i128; typedef long double L;
static const L u_=5.5e-20L, PI2=6.283185307179586476925286766559005768L;
#define MD 16                      /* M = 0..MD one by one, M >= MD+1 together */
static u128 B1,B2,GG[MD+2][3]; static L IB,BB,GL[3],ib4; static L sc[12],cc[12]; static double T4[MD][3];
static u128 rd(void){ unsigned long long h,l; if(scanf("%llx %llx",&h,&l)!=2) exit(2); return ((u128)h<<64)|l; }
static u128 mulhi(u128 x,u128 y){ uint64_t x0=x,x1=x>>64,y0=y,y1=y>>64; u128 a=(u128)x0*y0,b=(u128)x0*y1,c=(u128)x1*y0,d=(u128)x1*y1,m=(a>>64)+(uint64_t)b+(uint64_t)c; return d+(b>>64)+(c>>64)+(m>>64); }
static inline void cis(L t,L*c,L*s){ /* |t| <= 1/2; each coordinate within 1e-18 */
  L q=rintl(4*t),r=t-0.25L*q,y=PI2*r,z=y*y,p=sc[10],w=cc[11]; for(int k=9;k>=0;k--) p=sc[k]+z*p; for(int k=10;k>=1;k--) w=cc[k]+z*w;
  L sn=y*p,cs=1+z*w; switch(((int)q)&3){case 0:*c=cs;*s=sn;break;case 1:*c=-sn;*s=cs;break;case 2:*c=-cs;*s=-sn;break;default:*c=sn;*s=-cs;} }
#define J0 32                      /* offset for negative j */
#define JF 41
typedef struct{ L r[3],i[3],e[3]; } phi_t;
static L dmaxabs=0,farc=0;
/* Phi at j = -4h, h in list[0..nl-1] (increasing), for a given table g0,g1,g2 of (1/8) beta^{-4M} T_{4M+j}, j = 0,1,2 in units 2^-128 */
static void run(u128 mu,const u128*g,int far,int hmax,phi_t*out,L mul){
  u128 E[J0+JF+3]; for(int k=0;k<3;k++) E[J0+k]=mulhi(mu,g[k])<<2;
  for(int j=J0+3;j<J0+JF+3;j++) E[j]=E[j-1]+E[j-2]+E[j-3];
  for(int j=J0-1;j>=J0-4*hmax;j--) E[j]=E[j+3]-E[j+2]-E[j+1];
  static const int p[4]={1,0,0,1};
  L D[260]; int j; for(j=JF-1;j<=JF;j++){ u128 e=E[J0+j]; if(p[j&3]) e+=(u128)1<<127; D[j]=(L)(int64_t)(uint64_t)(e>>64)*0x1p-64L; if(fabsl(D[j])>dmaxabs) dmaxabs=fabsl(D[j]); }
  for(j=JF+1;;j++){ D[j]=-(BB-1)*D[j-1]-IB*D[j-2]; if(fabsl(D[j])+fabsl(D[j-1])<1e-21L||j>=250) break; }
  int N=j-1; L s=(fabsl(D[N])+fabsl(D[N+1]))*(1+1e-15L)+1e-22L; phi_t P={{IB,IB*IB,IB*IB*IB},{0,0,0},{14*s+1e-19L,16*s+1e-19L,25*s+1e-19L}};
  for(j=N-1;j>=-4*hmax;j--){
    L t,c,sn,eta=3e-18L; if(j>JF){ t=D[j]; } else { u128 e=E[J0+j]; if(p[j&3]) e+=(u128)1<<127; t=(L)(int64_t)(uint64_t)(e>>64)*0x1p-64L; }
    if(far) eta+=farc*powl(BB,-0.5L*j)*1.001L;
    cis(t,&c,&sn); L a=fabsl(P.r[0])+fabsl(P.i[0]),b=fabsl(P.r[1])+fabsl(P.i[1]),d=fabsl(P.r[2])+fabsl(P.i[2]); phi_t Q;
    Q.r[0]=IB*(P.r[0]+P.r[1]+P.r[2]); Q.i[0]=IB*(P.i[0]+P.i[1]+P.i[2]); Q.e[0]=(IB*(P.e[0]+P.e[1]+P.e[2])+8*u_*(a+b+d))*(1+1e-17L);
    Q.r[1]=IB*(c*P.r[0]-sn*P.i[0]); Q.i[1]=IB*(c*P.i[0]+sn*P.r[0]); Q.e[1]=(IB*P.e[0]+(eta+8*u_)*a)*(1+1e-17L);
    Q.r[2]=IB*(c*P.r[1]-sn*P.i[1]); Q.i[2]=IB*(c*P.i[1]+sn*P.r[1]); Q.e[2]=(IB*P.e[1]+(eta+8*u_)*b)*(1+1e-17L);
    P=Q; if(j<=0&&(j&3)==0) out[-j/4]=P; } }
/* Z_B, Z_C at j = -4h.  (S^n y)_a = delta_a - x_a/2, x = S^{-4h} x0, delta_a = (1/2) mu gam_a, and Phi_a = e(theta - (S^n y)_a/2) r_a, R_a = (-1)^{(1+x_a)/2} r_a:
 * e(-x_a/4) and the sign cancel in the ratio, so R_B : R_C = e(delta_B/2) Phi_B : e(delta_C/2) Phi_C. */
static void ZZ(const phi_t*P,L mu,const L*gam,L*zb,L*zc){
  for(int a=1;a<3;a++){ L c,s,*z=a==1?zb:zc; cis(0.25L*mu*gam[a],&c,&s); z[0]=c*P->r[a]-s*P->i[a]; z[1]=c*P->i[a]+s*P->r[a]; }
}
int main(void){
  B1=rd();B2=rd(); for(int M=0;M<MD+2;M++) for(int k=0;k<3;k++) GG[M][k]=rd();
  if(scanf("%Lf %Lf %Lf %Lf",&IB,&GL[0],&GL[1],&GL[2])!=4) return 2; BB=1/IB; ib4=IB*IB*IB*IB; (void)ib4;
  for(int M=0;M<MD;M++) for(int a=0;a<3;a++) if(scanf("%lf",&T4[M][a])!=1) return 2;          /* S^{4M} 1, exact in double */
  farc=1.27L*powl(IB,6.0L*(MD+1)); { L f=1; for(int k=0;k<12;k++){ if(k) f*=(L)(2*k)*(2*k-1); cc[k]=(k&1?-1:1)/f; } f=1; for(int k=0;k<12;k++){ if(k) f*=(L)(2*k)*(2*k+1); sc[k]=(k&1?-1:1)/f; } }
  long x,y,z,n=0,und=0; int hist[9]={0}; L best=1e9L,bt=0,small=1e9L,rel=1e9L; long ba=0,bb=0,sa=0,sb=0; int sM=0; double tmax=0; long cone=0; L tt[8];(void)tt;
  while(scanf("%ld %ld %ld",&x,&y,&z)==3){
    n++; u128 mu=((u128)(i128)y)*B1+((u128)(i128)z)*B2;                 /* fractional part: x is an integer, 0 < mu < 1 */
    L m=(L)(uint64_t)(mu>>64)*0x1p-64L; phi_t P[9]; int ok=1; long a=y/2,b=z/2; L sm=1e9L;
    for(int M=0;M<=MD&&ok;M++){ int h=M<2?M:2; run(mu,GG[M],0,h,P,1); L v,err,b4=powl(BB,4.0L*M);
      if(M==0){ L r=P[0].r[0]-P[0].r[2],i=P[0].i[0]-P[0].i[2]; v=sqrtl(r*r+i*i); err=(P[0].e[0]+P[0].e[2])*1.0000001L+1e-18L*(fabsl(P[0].r[0])+fabsl(P[0].i[0])); }
      else { int nb=M-h; L gam[3],zb[2],zc[2]; L q=powl(IB,4.0L*M);
        for(int k=0;k<3;k++) gam[k]=q*T4[nb][k]; ZZ(&P[h],m,gam,zb,zc);
        L w1=1,w2=2; for(int i=0;i<nb;i++){ /* z = pi delta S^{4i+2} 1, delta = (1/2) mu beta^{-4M} */
          L d=0.25L*PI2*m*q; L A=T4[i][0],B=T4[i][1],C=T4[i][2],a1=A+B,b1=A+C,c1=A,za=d*(a1+b1),zb_=d*(a1+c1),zc_=d*a1,X=2*za+zb_+zc_,k=cosl(X);
          L g11=1+4*cosl(za)*sinl(za+zb_)*sinl(zc_)/k,g12=2*cosl(za)*cosl(zb_-zc_)/k,g21=2*sinl(za+zb_)*sinl(zc_)/k,g22=cosl(zb_-zc_)/k,n1=w1*g11+w2*g21,n2=w1*g12+w2*g22; w1=n1;w2=n2; }
        L r=w1*zb[0]+w2*zc[0],i=w1*zb[1]+w2*zc[1]; v=sqrtl(r*r+i*i); err=(w1*P[h].e[1]+w2*P[h].e[2])*1.0000001L+2e-17L*(w1*(fabsl(zb[0])+fabsl(zb[1]))+w2*(fabsl(zc[0])+fabsl(zc[1])));
        b4=powl(BB,4.0L*h); }
      if(!(v>2*err)){ ok=0; printf("UNDECIDED %ld %ld %ld M=%d value %.3Le error %.3Le\n",x,y,z,M,v,err); }
      else { L vv=v*b4; if(vv<sm) sm=vv; if(M<=8&&vv<small){small=vv;sa=a;sb=b;sM=M;} if(v/err<rel) rel=v/err; } }
    if(ok){ run(mu,GG[MD+1],1,2,P,1); int done=0; L gam[3],zb[2],zc[2],q=powl(IB,8.0L); for(int k=0;k<3;k++) gam[k]=q*GL[k]; ZZ(&P[2],m,gam,zb,zc);
      L ez=2e-17L+powl(BB,4.0L-6*(MD+1)),eB=P[2].e[1]*1.0000001L+ez*(fabsl(zb[0])+fabsl(zb[1])),eC=P[2].e[2]*1.0000001L+ez*(fabsl(zc[0])+fabsl(zc[1]));
      for(int h=2;h<=8;h++){ /* V at level 4(M-h); from h to h+1 multiply by G with z = (pi/2) mu beta^{-4h-2} G (Lemma 1), which keeps V in the plane of the constraint */
        q=powl(IB,4.0L*h); L nc=zc[0]*zc[0]+zc[1]*zc[1],aC=sqrtl(nc);
        if(h>=5&&aC>4*eC){ L t=-(zb[0]*zc[0]+zb[1]*zc[1])/nc,et=(eB+(fabsl(t)+1)*eC)/(aC-eC)+1e-16L*(fabsl(t)+1),X=1.788L*m*q,sg=1.01L*X*X;
          if(t+et<0){ done=h; cone++; break; }
          if(t+et<1){ done=h; break; }
          L lo=(t-et)*(1-sg)*(1-1e-17L),hi=(t+et)/(1-(t+et)*sg)*(1+1e-17L); L e=2*floorl(hi/2);
          if((t+et)*sg<0.5L&&(e<2||e<lo)){ done=h; L tx=t+2*(h-5),dd=fabsl(tx-2*rintl(tx/2)); if(tx>1&&dd<best){best=dd;bt=tx;ba=a;bb=b;} if((double)tx>tmax) tmax=(double)tx; break; } }
        L d=0.25L*PI2*m*q*IB*IB,za=d*GL[0],zb_=d*GL[1],zc_=d*GL[2],X=2*za+zb_+zc_,k=cosl(X),g11=1+4*cosl(za)*sinl(za+zb_)*sinl(zc_)/k,g12=2*cosl(za)*cosl(zb_-zc_)/k,g21=2*sinl(za+zb_)*sinl(zc_)/k,g22=cosl(zb_-zc_)/k;
        for(int c=0;c<2;c++){ L x1=g11*zb[c]+g12*zc[c],x2=g21*zb[c]+g22*zc[c]; zb[c]=x1; zc[c]=x2; }
        L n1=g11*eB+g12*eC,n2=g21*eB+g22*eC,r=2e-18L*(fabsl(zb[0])+fabsl(zb[1])+4*(fabsl(zc[0])+fabsl(zc[1]))+aC*4); eB=(n1+r)*1.0000001L; eC=(n2+r*g21+2e-18L*(aC+fabsl(zc[0])+fabsl(zc[1])))*1.0000001L; }
      if(done) hist[done]++; else { ok=0; printf("UNDECIDED %ld %ld %ld M>=%d\n",x,y,z,MD+1); } }
    if(!ok) und++; }
  printf("strings %ld, undecided %ld; t < 0 (same sign, no zero possible) for %ld; decided at h = 5,6,7,8: %d %d %d %d; largest |D_40|,|D_41| = %.3Le (must be < 0.5)\n",n,und,cone,hist[5],hist[6],hist[7],hist[8],dmaxabs);
  printf("closest t (referred to h = 5) to an even integer: distance %.4Le, t = %.9Lf at (a,b) = (%ld,%ld); largest t %.1f\n",best,bt,ba,bb,tmax);
  printf("smallest beta^(4M)|c(nu_M)| for M <= 8: %.6Le at (%ld,%ld), M = %d; smallest value/error over M <= %d: %.1Le\n",small,sa,sb,sM,MD,rel);
  return 0; }
