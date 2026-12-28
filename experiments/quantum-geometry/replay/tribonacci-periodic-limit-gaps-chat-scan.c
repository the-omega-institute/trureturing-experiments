/* tribonacci-periodic-limit-gaps-chat-scan.c -- strict lower and upper bounds for |c(nu)| for ALL labels nu = frac(a/beta+b/beta^2), |a|,|b| <= R
 * (note tribonacci-periodic-limit-gaps.md, Section 4.4; the error analysis is written out there).
 *
 * Second implementation, independent of tribonacci_periodic_limit_gaps_chat_bounds.py (no ball-arithmetic library):
 *   - phases e(nu T_n): nu T_n mod 1 is kept exactly as a 128-bit fixed-point number (integer additions only);
 *   - block sums in binary64 with a running error bound;
 *   - the same tail bound (Theorem 2).
 * Compile:  gcc -O2 -ffp-contract=off ... -lm      (no -ffast-math)
 * Run:      PROGRAM R [amin amax [dump|thr]]   labels with 0 <= a <= R (or amin..amax); (-a,-b) is the complex conjugate
 *           dump: print every label;  thr (a number): print "CAND a b lower upper" when lower < thr
 *           (these labels are recomputed in ball arithmetic by tribonacci-periodic-limit-gaps-decide-small.py)
 * Reads and writes no file; everything goes to standard output.  Printed bounds are rounded outwards.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
typedef unsigned __int128 u128;
typedef __int128 i128;
#define NMAX 100

static u128 B1, B2;                         /* floor(2^128/beta), floor(2^128/beta^2) */
static const double U = 1.1102230246251565e-16;
static const double IB = 0.5436890126920763615708560, IB2 = 0.2955977425220847709809966, IB3 = 0.1607132447858388674481474;
/* |alpha| = beta^{-1/2} = 0.73735270576032767..., used below rounded up as 0.7373527057603277;
   G1, G2: l_A(alpha)(1/beta-1/alpha) and l_A(alpha)(1/beta^2-1/alpha^2), so that g = a G1 + b G2 */
static const double G1R = -0.2281554936539618192, G1I = 0.08585803275031322758, G2R = 0.1477988712610423855, G2I = 0.2348369075700632596;
static double TN[NMAX+3], IBN[NMAX+3], ABN[NMAX+3];

/* high 128 bits of a 128x128 product (floor) */
static u128 mulhi(u128 x, u128 y){
  uint64_t x0=(uint64_t)x, x1=(uint64_t)(x>>64), y0=(uint64_t)y, y1=(uint64_t)(y>>64);
  u128 p00=(u128)x0*y0, p01=(u128)x0*y1, p10=(u128)x1*y0, p11=(u128)x1*y1;
  u128 mid=(p00>>64)+(uint64_t)p01+(uint64_t)p10;
  return p11+(p01>>64)+(p10>>64)+(mid>>64);
}
/* certify |B1 - 2^128/beta| <= 4 (r+r^2+r^3 = 1 at r = 1/beta) and |B2 - B1^2/2^128| <= 5, hence |B2 - 2^128/beta^2| <= 10 */
static int check_constants(void){
  u128 r=B1, r2=mulhi(r,r), r3=mulhi(r2,r);
  /* at r: r + (r2 .. r2+1) + (r3 .. r3+2) ; must be <= 1 at r-3 and >= 1 at r+4 */
  u128 a=r-3; u128 a2=mulhi(a,a)+1, a3=mulhi(a2,a)+1;           /* upper bounds */
  u128 s=a+a2; if(s<a) return 0; u128 s2=s+a3; int over_low = s2<s;      /* overflow means >= 1 */
  u128 c=r+4; u128 c2=mulhi(c,c), c3=mulhi(c2,c);               /* lower bounds */
  u128 t=c+c2; int o1=t<c; u128 t2=t+c3; int o2=t2<t;
  u128 d = r2>B2 ? r2-B2 : B2-r2;
  (void)r3;
  return !over_low && (o1||o2) && d<=4;
}

static inline void e2pi(double t, double *c, double *s){       /* cos, sin of 2 pi t, |t|<=1/2, each within 1e-15 */
  double q = rint(4*t), r = t-0.25*q;                          /* exact, |r|<=1/8 */
  double y = 6.283185307179586477*r, z=y*y;
  double sn = y + y*z*(-1.0/6+z*(1.0/120+z*(-1.0/5040+z*(1.0/362880+z*(-1.0/39916800+z*(1.0/6227020800.0+z*(-1.0/1307674368000.0)))))));
  double cs = (1-0.5*z) + z*z*(1.0/24+z*(-1.0/720+z*(1.0/40320+z*(-1.0/3628800+z*(1.0/479001600+z*(-1.0/87178291200.0+z*(1.0/20922789888000.0)))))));
  switch(((int)q)&3){ case 0:*c=cs;*s=sn;break; case 1:*c=-sn;*s=cs;break; case 2:*c=-cs;*s=-sn;break; default:*c=sn;*s=-cs; }
}

typedef struct { double lo, hi, s, nu, phi, imdev; int n, sgn; } res_t;

static int label(long a, long b, res_t *R){
  u128 D0 = (u128)(i128)a*B1 + (u128)(i128)b*B2;
  u128 D[3]; D[0]=D0; D[1]=2*D0; D[2]=4*D0;                    /* T_0,T_1,T_2 = 1,2,4 */
  double ab = (double)(labs(a)+labs(b));
  double gr = a*G1R+b*G2R, gi = a*G1I+b*G2I;
  double ag = sqrt(gr*gr+gi*gi)*(1+1e-14)+ab*1e-15;            /* >= |gamma| */
  double Ar=2,Ai=0,Br=1,Bi=0,Cr=0,Ci=0, EA=0,EB=0,EC=0;        /* weights (2,1,0) */
  double Pr=1,Pi=0,Qr=0,Qi=0,Rr=0,Ri=0;                        /* weights (1,0,0), floating point only */
  R->nu = (double)(uint64_t)(D0>>64)*0x1p-64;
  int n=0;
  double S0 = 2*ag/(1-0.7373527057603277)*(1+1e-12);
  for(;;){
    if(n>=12 && (n&3)==0){
      double S = S0*ABN[n]*(1+1e-12);
      if(6.283185307179587*S<3e-4 || n>=NMAX){
        double mr=IB*Ar+IB2*Br+IB3*Cr, mi=IB*Ai+IB2*Bi+IB3*Ci;
        double hA=sqrt(Ar*Ar+Ai*Ai), hB=sqrt(Br*Br+Bi*Bi), hC=sqrt(Cr*Cr+Ci*Ci);
        double w=(IB*(hA+EA)+IB2*(hB+EB)+IB3*(hC+EC))*(1+1e-14);
        double err=(6.283185307179587*S*w + IB*EA+IB2*EB+IB3*EC + 2e-15*w)*(1+1e-14);
        double m=sqrt(mr*mr+mi*mi);
        if(err<=1e-3*m || n>=NMAX){
          double lo=(m*(1-1e-14)-err), hi=(m*(1+1e-14)+err);
          R->lo = lo>0 ? lo*IBN[n]*(1-1e-13) : 0; R->hi=hi*IBN[n]*(1+1e-13); R->n=n;
          double pr=IB*Pr+IB2*Qr+IB3*Rr, pi=IB*Pi+IB2*Qi+IB3*Ri;
          double p=m/sqrt(2.0);                                 /* |Phi_A-Phi_C|/sqrt2 */
          double br=mr-2*pr, bi=mi-2*pi;                        /* Phi_B = c - 2 Phi_A */
          double q=3/sqrt(6.0)*sqrt(br*br+bi*bi);
          double N=sqrt(p*p+q*q);
          R->phi=N*IBN[n]; R->s=p/N; R->sgn=(mr*br+mi*bi)>=0?1:-1;   /* sign of c/Phi_B: +1 or -1 */
          R->imdev = fabs(mr*bi-mi*br)/(N*N);                   /* common phase: must be ~0 */
          return lo>0;
        }
      }
    }
    /* phase of sigma^n(A) */
    double t=(double)(int64_t)(uint64_t)(D[0]>>64)*0x1p-64, c,s;
    e2pi(t,&c,&s);
    double eta = 2e-15 + 6.3*TN[n]*ab*0x1p-128*10;              /* constants B1,B2 are known within 10 units */
    double h = eta+4e-16;
    double mA=fabs(Ar)+fabs(Ai), mB=fabs(Br)+fabs(Bi), mC=fabs(Cr)+fabs(Ci);
    double nAr=Ar+(c*Br-s*Bi), nAi=Ai+(c*Bi+s*Br), nBr=Ar+(c*Cr-s*Ci), nBi=Ai+(c*Ci+s*Cr);
    double nEA=(EA+EB+h*mB+U*mA)*(1+1e-15), nEB=(EA+EC+h*mC+U*mA)*(1+1e-15);
    Cr=Ar;Ci=Ai;EC=EA; Ar=nAr;Ai=nAi;EA=nEA; Br=nBr;Bi=nBi;EB=nEB;
    double nPr=Pr+(c*Qr-s*Qi), nPi=Pi+(c*Qi+s*Qr), nQr=Pr+(c*Rr-s*Ri), nQi=Pi+(c*Ri+s*Rr);
    Rr=Pr;Ri=Pi;Pr=nPr;Pi=nPi;Qr=nQr;Qi=nQi;
    u128 d=D[0]+D[1]+D[2]; D[0]=D[1];D[1]=D[2];D[2]=d;
    n++;
  }
}

#define KEEP 40
typedef struct { double key; long a,b; res_t r; } rec_t;
static void keep(rec_t *L, double key, long a, long b, const res_t *r){
  if(key>=L[KEEP-1].key) return;
  int i=KEEP-1; while(i>0 && L[i-1].key>key){ L[i]=L[i-1]; i--; }
  L[i].key=key;L[i].a=a;L[i].b=b;L[i].r=*r;
}
int main(int argc,char**argv){
  long R=argc>1?atol(argv[1]):10, amin=argc>2?atol(argv[2]):0, amax=argc>3?atol(argv[3]):R;
  B1=((u128)0x8b2f3400b4fdbf8eULL<<64)|0x6d7db994b8309de7ULL; B2=((u128)0x4bac4b2ce75e4cb8ULL<<64)|0x96fa691130d7e640ULL;
  if(!check_constants()){ puts("constant check FAILED"); return 1; }
  int dump = argc>4 && !strcmp(argv[4],"dump");
  double thr = (argc>4 && !dump) ? atof(argv[4]) : 0;
  static long sless[16]; static long hs[401];
  TN[0]=1;TN[1]=2;TN[2]=4; for(int i=3;i<NMAX+3;i++) TN[i]=(TN[i-1]+TN[i-2]+TN[i-3])*(1+1e-14);
  IBN[0]=1; for(int i=1;i<NMAX+3;i++) IBN[i]=IBN[i-1]*IB; ABN[0]=1; for(int i=1;i<NMAX+3;i++) ABN[i]=ABN[i-1]*0.7373527057603277*(1+1e-15);
  static rec_t Lc[KEEP], Ls[KEEP]; for(int i=0;i<KEEP;i++) Lc[i].key=Ls[i].key=1e300;
  long total=0,pos=0; int nmax=0; double minlo=1e300, maxim=0, maxrel=0;
  static long hist[200]; static double sc2[64],sp2[64],smin[64],smax[64]; static long sct[64];
  for(int i=0;i<64;i++) smin[i]=1e300;
  for(long a=amin;a<=amax;a++) for(long b=-R;b<=R;b++){
    if(a==0&&b<=0) continue;
    res_t r; int ok=label(a,b,&r);
    total+=2; if(ok) pos+=2; else if(thr<=0) printf("NOT DECIDED %ld %ld lo %.3e hi %.3e\n",a,b,r.lo,r.hi);
    if(r.lo<thr) printf("CAND %ld %ld %.6e %.6e\n",a,b,r.lo*(1-1e-6),r.hi*(1+1e-6));   /* printed outwards */
    { double e=0.1; for(int i=1;i<=10;i++,e*=0.1) if(r.s<e) sless[i]+=2; }
    { double an=(2/M_PI)*asin(r.s<1?r.s:1)*r.sgn; hs[(int)floor(200*an+200.0)]+=2; }
    if(dump) printf("%ld %ld %.17g %.17g %.17g\n",a,b,r.nu,r.lo,r.hi);
    double rel=(r.hi-r.lo)/r.hi;
    if(r.n>nmax) nmax=r.n;
    if(r.lo<minlo) minlo=r.lo;
    if(r.imdev>maxim) maxim=r.imdev;
    if(rel>maxrel) maxrel=rel;
    keep(Lc,r.lo,a,b,&r); keep(Ls,r.s,a,b,&r);
    int h=(int)(200*(2/M_PI)*asin(r.s<1?r.s:1)); if(h>199)h=199; hist[h]+=2;
    double gr=a*G1R+b*G2R, gi=a*G1I+b*G2I; double g=sqrt(gr*gr+gi*gi)/0.14135370756354274; /* |nu-nu'| */
    int k=(int)floor(2*log2(g))+8; if(k<0)k=0; if(k>63)k=63;
    sct[k]+=2; sc2[k]+=2*r.hi*r.hi; sp2[k]+=2*r.phi*r.phi; if(r.lo<smin[k])smin[k]=r.lo; if(r.hi>smax[k])smax[k]=r.hi;
  }
  printf("R = %ld, a = %ld..%ld: labels %ld (each (a,b) with its mirror (-a,-b)), strict lower bound > 0: %ld, largest level %d, largest relative width of an enclosure %.2e\n",R,amin,amax,total,pos,nmax,maxrel);
  printf("smallest strict lower bound %.6e\n",minlo*(1-1e-6));
  printf("largest |Im|-deviation from a common phase of (Phi_A,Phi_B,Phi_C): %.2e (floating point)\n",maxim);
  puts("smallest |c|:   a b nu lower upper s=|c|/(sqrt2|Phi|) |Phi|");
  for(int i=0;i<KEEP&&Lc[i].key<1e299;i++) printf("  %6ld %6ld %.12f %.9e %.9e %.4e %.4e n=%d\n",Lc[i].a,Lc[i].b,Lc[i].r.nu,Lc[i].r.lo*(1-1e-9),Lc[i].r.hi*(1+1e-9),Lc[i].r.s,Lc[i].r.phi,Lc[i].r.n);
  puts("smallest s:     a b nu lower upper s |Phi|");
  for(int i=0;i<KEEP&&Ls[i].key<1e299;i++) printf("  %6ld %6ld %.12f %.9e %.9e %.4e %.4e n=%d\n",Ls[i].a,Ls[i].b,Ls[i].r.nu,Ls[i].r.lo*(1-1e-9),Ls[i].r.hi*(1+1e-9),Ls[i].r.s,Ls[i].r.phi,Ls[i].r.n);
  puts("shells of |nu-nu'| (factor sqrt2): from, labels, rms|c|, rms|Phi|, min|c|, max|c|");
  for(int k=0;k<64;k++) if(sct[k]) printf("  %10.3f %12ld %.4e %.4e %.4e %.4e\n",pow(2,(k-8)/2.0),sct[k],sqrt(sc2[k]/sct[k]),sqrt(sp2[k]/sct[k]),smin[k],smax[k]);
  puts("histogram of (2/pi) asin s, 20 bins:"); for(int i=0;i<20;i++){ long t=0; for(int j=0;j<10;j++) t+=hist[10*i+j]; printf(" %.4f",(double)t/total*20);} puts("");
  puts("number of labels with s < 10^-i, and the same divided by labels*10^-i:");
  { double e=0.1; for(int i=1;i<=10;i++,e*=0.1) printf("  i=%d %10ld %.4f\n",i,sless[i],sless[i]/(total*e)); }
  puts("histogram of the signed angle (2/pi) asin(s) * sign(c/Phi_B) in (-1,1), 40 bins, density 1 = uniform:");
  hs[399]+=hs[400]; for(int i=0;i<40;i++){ long t=0; for(int j=0;j<10;j++) t+=hs[10*i+j]; printf(" %.3f",(double)t/total*40);} puts("");
  if(thr>0){ printf("RESULT: |c| > 0 for every label, except %ld of the CAND labels (half a >= 0) whose lower bound is 0 here: recompute them with tribonacci-periodic-limit-gaps-decide-small.py\n",(total-pos)/2); return 0; }
  printf("RESULT: %s\n",pos==total?"every |c| > 0":"SOME LABELS NOT DECIDED");
  return pos==total?0:1;
}
