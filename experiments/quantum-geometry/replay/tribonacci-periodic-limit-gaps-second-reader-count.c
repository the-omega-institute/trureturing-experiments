/* tribonacci-periodic-limit-gaps-second-reader-count.c -- second reader (note tribonacci-periodic-limit-gaps.md, Section 3): number of eigenvalues below E of the open chain with hoppings t_j = rho^{k(W_j)}, k = (2,1,0), W the Tribonacci word, N sites (floating point).
 * Pivots of H - E: d_1 = -E, d_{j+1} = -E - t_j^2/d_j; the number of negative pivots is the number of eigenvalues below E (Sylvester).
 * Compile:  gcc -O2 ...      Run:  PROGRAM < INPUT > OUTPUT   (see tribonacci-periodic-limit-gaps-second-reader-square-root.py)
 * stdin: N, then lines "rho E"; stdout: counts. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(void){ long N; if(scanf("%ld",&N)!=1) return 2; char*w=malloc(4*(size_t)N+64),*v=malloc(4*(size_t)N+64); size_t n=1; w[0]=0;
  while(n<(size_t)N){ size_t m=0; for(size_t i=0;i<n&&m<(size_t)N+8;i++){ if(w[i]==0){v[m++]=0;v[m++]=1;} else if(w[i]==1){v[m++]=0;v[m++]=2;} else v[m++]=0; } char*t=w;w=v;v=t; n=m; }
  double r,E; while(scanf("%lf %lf",&r,&E)==2){ double s[3]={r*r*r*r,r*r,1.0},d=-E; long c=d<0; for(long j=0;j<N-1;j++){ if(d==0) d=1e-300; d=-E-s[(int)w[j]]/d; c+=d<0; } printf("%ld\n",c); fflush(stdout); }
  free(w);free(v); return 0; }
