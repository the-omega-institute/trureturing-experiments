/* tribonacci-periodic-limit-gaps-gap-width.c -- floating-point evidence for the gap width (note tribonacci-periodic-limit-gaps.md, Section 3.2):
 * gap edges of the open chain with N bonds of the Tribonacci word, hopping (rho^2,rho,1), rho = 1-x.
 * In a gap with IDS nu the number of levels below E is nu*N + O(1).  The edges are read off as the levels number
 * floor(nu*(N+1))-J (from below) and floor(nu*(N+1))+1+J (from above); J > 0 skips the few end states and the bounded counting error.
 * Levels by bisection on Sturm counts (binary64).
 * Compile:  gcc -O2 ... -lm      Run:  PROGRAM N x a b c_abs       (c_abs = |c(nu)|, e.g. from tribonacci_periodic_limit_gaps_chat_bounds.py label a b)
 * Reads and writes no file. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static unsigned char *w; static long N; static double t2[3];
static long below(double E){                 /* number of eigenvalues < E of the (N+1)-site chain */
  long c=0; double d=-E; if(d<0) c++;
  for(long j=0;j<N;j++){ if(d==0) d=1e-300; d=-E-t2[w[j]]/d; if(d<0) c++; }
  return c;
}
static double level(long k,double lo,double hi){ /* k-th smallest eigenvalue, k>=1 */
  for(int i=0;i<46;i++){ double m=0.5*(lo+hi); if(below(m)>=k) hi=m; else lo=m; }
  return 0.5*(lo+hi);
}
int main(int c,char**v){
  if(c!=6){ fprintf(stderr,"usage: PROGRAM N x a b c_abs\n"); return 2; }
  N=atol(v[1]); double x=atof(v[2]); long a=atol(v[3]), b=atol(v[4]); double cabs=atof(v[5]);
  double beta=1.8392867552141612, nu=a/beta+b/beta/beta; nu-=floor(nu);
  w=malloc(N+8); long L=1; w[0]=0;           /* W = sigma^n(A): A_{n+1} = A_n B_n; use A_{n+3} = A_{n+2} A_{n+1} A_n */
  long T0=1,T1=2,T2=4; w[1]=1; w[2]=0; w[3]=2; L=4;
  while(L<N){ long T3=T0+T1+T2; for(long i=0;i<T1&&L+i<N;i++) w[L+i]=w[i]; for(long i=0;i<T0&&L+T1+i<N;i++) w[L+T1+i]=w[i]; L=T3; T0=T1;T1=T2;T2=T3; }
  double rho=1-x; t2[0]=rho*rho*rho*rho; t2[1]=rho*rho; t2[2]=1;
  double th=M_PI*(1-nu), E0=2*cos(th)*(1-x*(2/beta+1/beta/beta)), h=fmax(20*cabs*x,40*x*x);
  long k=(long)floor(nu*(N+1)); double ratio=0;
  printf("(%ld,%ld) nu=%.9f x=%g N=%ld predicted centre %.9f width 4|c|x=%.6e\n",a,b,nu,x,N,E0,4*cabs*x);
  for(int J=3;J<=6;J+=3){ double lo=level(k-J,E0-h,E0+h), hi=level(k+1+J,E0-h,E0+h); ratio=(hi-lo)/(4*cabs*x);
    printf("   J=%d edges %.10f %.10f width %.6e  width/(4|c|x) = %.5f  centre-predicted = %.3e (x^2=%.1e)\n",J,lo,hi,hi-lo,(hi-lo)/(4*cabs*x),0.5*(lo+hi)-E0,x*x); }
  printf("RESULT: width/(4|c|x) = %.3f\n",ratio);
  return 0;
}
