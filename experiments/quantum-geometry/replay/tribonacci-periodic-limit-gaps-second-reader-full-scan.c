/* tribonacci-periodic-limit-gaps-second-reader-full-scan.c -- second reader (note tribonacci-periodic-limit-gaps.md, Section 4.4):
 * |c(nu)| > 0 for every label nu = a/beta + b/beta^2 mod 1, 0 <= a <= R, |b| <= R (the other half follows by complex conjugation).  Own derivation, own code.
 * Compile:  gcc -O3 -march=native -fno-math-errno ... -lm   (the two last options only make it faster: the bounds below hold with and without fused multiply-add; no -ffast-math)
 * Run:      PROGRAM < INPUT > OUTPUT;  INPUT is written, and OUTPUT is read, by tribonacci-periodic-limit-gaps-second-reader-full-scan.py
 *
 * y = a (1/beta 1 - e_A) + b (1/beta^2 1 - e_B) is linear in (a,b), so D_n = (S^n y)_A = a al_n + b ga_n exactly, al_n = T_n/beta - (S^n e_A)_A, ga_n = T_n/beta^2 - (S^n e_B)_A.
 * w_0 = (2,1,0), w_{n+1} = (1/beta) S(D_n) w_n = (1/beta)(w_A + U w_B, w_A + U w_C, w_A), U = e(a al_n) e(b ga_n); c = Phi^(n) w_n and, with g = (1, beta-1, 1/beta), S g = beta g,
 *     |c - f.w_N| <= |Phi^(N) - f|_g max_a |w_a|/g_a <= Ctail (|D_N| + |D_{N+1}|) max_a |w_a|/g_a     (tribonacci_periodic_limit_gaps_second_reader_chat.py for the first factor).
 * Rounding, u = 2^-53: table entries of e(.) within 8.1e-17 (cis error 1e-18 per coordinate, then rounding to double), product of two unit numbers within
 *     (1+sqrt2)u: |U~ - U| <= 1.62e-16 + 2.69e-16 = 4.31e-16; U~ w: 7.0e-16 |w|; sum and multiplication by 1/beta: 3u.  In the norm max |w_a|/g_a the matrices (1/beta)S(.) are contractions, so
 *     E_{n+1} <= E_n + kappa M_n, M_n = max (|Re|+|Im|)_a/g_a, kappa = 7e-16 (needed: 6.53e-16 for A, 5.9e-16 for B, 2.3e-16 for C).
 * f.w: |f.(w~-w)| <= 0.88 E, evaluation 5u 0.88 M <= 5e-16 M.  A label is decided when |f.w~| (1-1e-14) > 1.0001 (0.88 E + 5e-16 M + tail (M+E)).
 * stdin: R N tail limit, then 1/beta, 1/beta^2, 1/beta^3, 1/g_B, 1/g_C, then N lines with al_n, ga_n in units of 2^-128 (two's complement, hex halves).
 * stdout: every undecided label and every label with |f.w~| < limit; summary. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef unsigned __int128 u128; typedef long double L;
static u128 rd(void){ unsigned long long h,l; if(scanf("%llx %llx",&h,&l)!=2) exit(2); return ((u128)h<<64)|l; }
static L sc[12],cc[12];
static void cis(L t,L*c,L*s){ L q=rintl(4*t),r=t-0.25L*q,y=6.283185307179586476925286766559005768L*r,z=y*y,p=sc[10],w=cc[11]; for(int k=9;k>=0;k--) p=sc[k]+z*p; for(int k=10;k>=1;k--) w=cc[k]+z*w;
  L sn=y*p,cs=1+z*w; switch(((int)q)&3){case 0:*c=cs;*s=sn;break;case 1:*c=-sn;*s=cs;break;case 2:*c=-cs;*s=-sn;break;default:*c=sn;*s=-cs;} }
#define W 64
int main(void){
  long R; int N; double tail,limit,ib,ib2,ib3,igb,igc; if(scanf("%ld %d %lf %lf %lf %lf %lf %lf %lf",&R,&N,&tail,&limit,&ib,&ib2,&ib3,&igb,&igc)!=9) return 2;
  { L f=1; for(int k=0;k<12;k++){ if(k) f*=(L)(2*k)*(2*k-1); cc[k]=(k&1?-1:1)/f; } f=1; for(int k=0;k<12;k++){ if(k) f*=(L)(2*k)*(2*k+1); sc[k]=(k&1?-1:1)/f; } }
  long nb=(2*R+1+W-1)/W; double*TA=malloc(sizeof(double)*2*N*(R+1)),*TB=aligned_alloc(64,sizeof(double)*2*N*nb*W); if(!TA||!TB) return 3;
  for(int n=0;n<N;n++){ u128 al=rd(),ga=rd(); L c,s;
    for(long a=0;a<=R;a++){ u128 t=al*(u128)a; cis((L)(int64_t)(uint64_t)(t>>64)*0x1p-64L,&c,&s); TA[2*(a*N+n)]=c; TA[2*(a*N+n)+1]=s; }
    for(long k=0;k<nb*W;k++){ long b=k-R; u128 t=ga*(u128)(__int128)b; cis((L)(int64_t)(uint64_t)(t>>64)*0x1p-64L,&c,&s); double*p=TB+2*W*(N*(k/W)+n); p[k%W]=c; p[W+k%W]=s; } }
  long total=0,und=0,listed=0; double best=1e9; long ba=0,bb=0; long hist[24]={0}; double maxE=0,maxM=0;
  for(long bk=0;bk<nb;bk++) for(long a=0;a<=R;a++){
    double Ar[W],Ai[W],Br[W],Bi[W],Cr[W],Ci[W],E[W],M[W],V[W],Lb[W] __attribute__((aligned(64))); const double*ta=TA+2*a*N,*tb=TB+2*W*N*bk;
    for(int k=0;k<W;k++){ Ar[k]=2;Ai[k]=0;Br[k]=1;Bi[k]=0;Cr[k]=0;Ci[k]=0;E[k]=0; }
    for(int n=0;n<N;n++){ double c1=ta[2*n],s1=ta[2*n+1]; const double*c2=tb+2*W*n,*s2=c2+W;
      for(int k=0;k<W;k++){ double mA=fabs(Ar[k])+fabs(Ai[k]),mB=(fabs(Br[k])+fabs(Bi[k]))*igb,mC=(fabs(Cr[k])+fabs(Ci[k]))*igc,m=mA>mB?mA:mB; m=m>mC?m:mC; E[k]+=7e-16*m;
        double ur=c1*c2[k]-s1*s2[k],ui=c1*s2[k]+s1*c2[k],pr=ur*Br[k]-ui*Bi[k],pi=ur*Bi[k]+ui*Br[k],qr=ur*Cr[k]-ui*Ci[k],qi=ur*Ci[k]+ui*Cr[k];
        double ar=(Ar[k]+pr)*ib,ai=(Ai[k]+pi)*ib,br=(Ar[k]+qr)*ib,bi=(Ai[k]+qi)*ib; Cr[k]=Ar[k]*ib; Ci[k]=Ai[k]*ib; Ar[k]=ar; Ai[k]=ai; Br[k]=br; Bi[k]=bi; } }
    for(int k=0;k<W;k++){ double mA=fabs(Ar[k])+fabs(Ai[k]),mB=(fabs(Br[k])+fabs(Bi[k]))*igb,mC=(fabs(Cr[k])+fabs(Ci[k]))*igc,m=mA>mB?mA:mB; m=m>mC?m:mC; M[k]=m;
      double x=ib*Ar[k]+ib2*Br[k]+ib3*Cr[k],y=ib*Ai[k]+ib2*Bi[k]+ib3*Ci[k]; V[k]=sqrt(x*x+y*y); Lb[k]=V[k]*(1-1e-14)-1.0001*(0.88*E[k]+5e-16*M[k]+tail*(M[k]+E[k])); }
    for(int k=0;k<W;k++){ long b=bk*W+k-R; if(b>R||(a==0&&b<=0)) continue; total++; if(E[k]>maxE) maxE=E[k]; if(M[k]>maxM) maxM=M[k];
      if(!(Lb[k]>0)){ und++; printf("U %ld %ld %.17e %.17e\n",a,b,V[k],E[k]); } else { if(Lb[k]<best){best=Lb[k];ba=a;bb=b;} if(V[k]<limit){ listed++; printf("L %ld %ld %.17e %.17e\n",a,b,V[k],Lb[k]); } }
      int h=V[k]>0?(int)floor(-log10(V[k])):23; if(h<0) h=0; if(h>23) h=23; hist[h]++; } }
  printf("S %ld %ld %ld %.6e %ld %ld %.3e %.3e\n",total,und,listed,best,ba,bb,maxE,maxM); printf("H"); for(int i=0;i<24;i++) printf(" %ld",hist[i]); printf("\n"); return 0; }
