/* Exact check of C1, F1, F2 on ALL simple graphs with n vertices (n<=7); vertices 0,1,2 are the terminals.
   Model: Z = sum over colourings c: V->{0,1,2} of 2^{m(c)} 4^{k(c)}, m = monochromatic edges, k = components of the
   monochromatic subgraph.  Patterns (a,b,t,c,g,kappa) as in result.md.  Integer arithmetic (int64, no overflow for n<=7).
   C1 = 24a+30b-12t+2c+5g-9kappa,  F1 = 8a+g-2t-2kappa,  F2 = 2c+2g-4b-6t-3kappa.
   Output: one line "n=.. graphs=.. negC1=.. negF1=.. negF2=.. identity_fail=.." */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
static int n,NE,eu[64],ev[64];
static int findp(int*p,int x){while(p[x]!=x){p[x]=p[p[x]];x=p[x];}return x;}
int main(int argc,char**argv){
  n=atoi(argv[1]); if(n<3||n>7){fprintf(stderr,"n in 3..7\n");return 2;}
  NE=0;for(int u=0;u<n;u++)for(int v=u+1;v<n;v++){eu[NE]=u;ev[NE]=v;NE++;}
  long NF=1L<<NE; unsigned char*ck=malloc(NF),*tp=malloc(NF);
  for(long F=0;F<NF;F++){int p[16];for(int i=0;i<n;i++)p[i]=i;
    for(int e=0;e<NE;e++)if(F>>e&1){int a=findp(p,eu[e]),b=findp(p,ev[e]);if(a!=b)p[a]=b;}
    int k=0;for(int i=0;i<n;i++)if(findp(p,i)==i)k++;ck[F]=k;
    int r0=findp(p,0),r1=findp(p,1),r2=findp(p,2);
    /* terminal connectivity: 0 all, 1 only 01, 2 only 02, 3 only 12, 4 none */
    tp[F]=(r0==r1&&r1==r2)?0:(r0==r1)?1:(r0==r2)?2:(r1==r2)?3:4;}
  int NC=1;for(int i=0;i<n;i++)NC*=3;
  long*mono=malloc(sizeof(long)*NC);int*tc=malloc(sizeof(int)*NC);
  for(int c=0;c<NC;c++){int col[16],x=c;for(int i=0;i<n;i++){col[i]=x%3;x/=3;}
    long M=0;for(int e=0;e<NE;e++)if(col[eu[e]]==col[ev[e]])M|=1L<<e;mono[c]=M;
    /* terminal colour type: 0 all same, 1 only 01 same, 2 only 02 same, 3 only 12 same, 4 all different */
    tc[c]=(col[0]==col[1]&&col[1]==col[2])?0:(col[0]==col[1])?1:(col[0]==col[2])?2:(col[1]==col[2])?3:4;}
  long negC1=0,negF1=0,negF2=0,idf=0,tight=0;
  for(long S=0;S<NF;S++){
    int64_t a=0,b=0,t=0,cc=0,g=0,kk=0;
    for(int c=0;c<NC;c++){long F=S&mono[c];int64_t w=(int64_t)1<<(__builtin_popcountl(F)+2*ck[F]);int T=tp[F],C=tc[c];
      if(C==0){ if(T==0)a+=w; else if(T==4)t+=w; else b+=w; }
      else if(C==4) kk+=w;
      else { int conn=(T==0)||(T==C); if(conn)cc+=w; else g+=w; } }
    int64_t C1=24*a+30*b-12*t+2*cc+5*g-9*kk,F1=8*a+g-2*t-2*kk,F2=2*cc+2*g-4*b-6*t-3*kk;
    if(C1!=3*F1+F2+34*b)idf++;
    if(C1<0)negC1++; if(F1<0)negF1++; if(F2<0)negF2++; if(C1==0)tight++;
  }
  printf("n=%d graphs=%ld negC1=%ld negF1=%ld negF2=%ld identity_fail=%ld tightC1=%ld\n",n,NF,negC1,negF1,negF2,idf,tight);
  return 0;
}
