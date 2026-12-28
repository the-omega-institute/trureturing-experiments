/* tribonacci-periodic-limit-gaps-square-root-law.c -- floating-point check of the first-order law for the integrated density of states
 * (note tribonacci-periodic-limit-gaps.md, Section 3.1):
 *   IDS(2cos(theta0)+x(p0+kappa)) = nu + sign(kappa) x sqrt(max(0,kappa^2-4|c|^2))/(2 pi sin(theta0)) + o(x).
 * Sturm count (binary64) on the open chain with N bonds of the Tribonacci word, hopping (rho^2,rho,1), rho = 1-x.
 * Compile:  gcc -O2 ... -lm      Run:  PROGRAM N x a b c_abs       (c_abs = |c(nu)|, e.g. from tribonacci_periodic_limit_gaps_chat_bounds.py label a b)
 * Reads and writes no file.  The last line gives the largest |(IDS-nu)/x - law| of the nine energies. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static unsigned char *w; static long N; static double t2[3];
static long below(double E){ long c=0; double d=-E; if(d<0) c++; for(long j=0;j<N;j++){ if(d==0) d=1e-300; d=-E-t2[w[j]]/d; if(d<0) c++; } return c; }
int main(int c,char**v){
  if(c!=6){ fprintf(stderr,"usage: PROGRAM N x a b c_abs\n"); return 2; }
  N=atol(v[1]); double x=atof(v[2]); long a=atol(v[3]), b=atol(v[4]); double cabs=atof(v[5]);
  double beta=1.8392867552141612, nu=a/beta+b/beta/beta; nu-=floor(nu);
  w=malloc(N+8); long T0=1,T1=2,T2=4,L=4; w[0]=0;w[1]=1;w[2]=0;w[3]=2;
  while(L<N){ long T3=T0+T1+T2; for(long i=0;i<T1&&L+i<N;i++) w[L+i]=w[i]; for(long i=0;i<T0&&L+T1+i<N;i++) w[L+T1+i]=w[i]; L=T3; T0=T1;T1=T2;T2=T3; }
  double rho=1-x; t2[0]=rho*rho*rho*rho; t2[1]=rho*rho; t2[2]=1;
  double th=M_PI*(1-nu), E0=2*cos(th)*(1-x*(2/beta+1/beta/beta)), m[]={-4,-2,-1.3,-0.8,0,0.8,1.3,2,4}, dev=0;
  printf("(%ld,%ld) nu=%.9f x=%g N=%ld 2|c|=%.6e\n",a,b,nu,x,N,2*cabs);
  for(int i=0;i<9;i++){ double k=m[i]*2*cabs, E=E0+x*k; long n=below(E);
    double pr=k*k>4*cabs*cabs?sqrt(k*k-4*cabs*cabs)/(2*M_PI*sin(th)):0; if(k<0) pr=-pr;
    printf("   kappa/(2|c|)=%5.2f  count-nu*(N+1) = %10.2f  law: %10.2f   (count-nu(N+1))/(x(N+1)) = %+.6e  law %+.6e\n",m[i],n-nu*(N+1),pr*x*(N+1),(n-nu*(N+1))/(x*(N+1)),pr);
    dev=fmax(dev,fabs((n-nu*(N+1))/(x*(N+1))-pr)); }
  printf("RESULT: largest |(IDS-nu)/x - law| = %.1e\n",dev);
  return 0; }
