/* Second reader, part 3: exhaustive search for a counterexample to Lemma 6 of the note, exact integers.
 *
 * Vertices 0,1,2 are the near terminals, 3..n-1 are hidden.  An edge bundle on a pair is a product of same-ray factors c+o*I and of factors
 * K or z+(y-z)K issued by a near terminal t (its "group").  For an open set of same-ray edges and a cluster X the factors K of group t entering X
 * are multiplied in the algebra  K*K = K+2I, K*I = 2I, I*I = I;  the product A0 + A1 K + A2 I gives the weight of "group t not touched",
 * "loose arm" and "tight arm" (if t itself lies in X everything is in I).  This is a third way to compute the pinned law: no bits sigma, no kappa,
 * no hosts.  The cluster of type v has weight A_v k_v(o,o,o).
 *
 * Checked for every graph:  P(A_t and B_t) P >= P(A_t) P(B_t)  for t = 0,1,2,
 *        (1-P(L)) E[N_p ; n>=2] <= P(L) E[N_p ; n=1]   and the same with the indicator of K_p,   for the three pairs p.
 *
 * usage: a.out 4            all bundles of the long list on the six pairs of 4 vertices
 *        a.out 5 A|B|C      5 vertices, three short lists of bundles, exhaustive
 *        a.out n random N seed
 * last argument, two controls that must fail:
 *   "break"     the weight k_v(o,o,o) of a cluster with a tight arm is multiplied by the number of touched groups cubed (not a pinned law; breaks (1))
 *   "unpinned"  the weight of a configuration is its true contribution, summed over the rays of the near terminals, in place of the value at (o,o,o)
 *               (breaks (2), rarely (1): a chain makes two near terminals share a ray more often, and then further chains on them weigh more)
 * "dump": also print the probabilities of every graph (to compare with another program).
 * Last line: RESULT: as stated / RESULT: FAILED
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
#define MAXP 203
static int NV,NP,part[MAXP][6],jn[MAXP][6][6],BRK=0,DUMP=0;
static int find_part(int*p){ for(int i=0;i<NP;i++) if(!memcmp(part[i],p,sizeof(int)*NV)) return i; return -1; }
static void gen(int i,int*p,int mx){ if(i==NV){ memcpy(part[NP++],p,sizeof(int)*NV); return; } for(int c=0;c<=mx+1;c++){ p[i]=c; gen(i+1,p,c>mx?c:mx); } }
static void canon(int*p){ int s[6],n=0; for(int i=0;i<6;i++)s[i]=-1; for(int i=0;i<NV;i++){ if(s[p[i]]<0)s[p[i]]=n++; p[i]=s[p[i]]; } }
static void mul(u128 a,u128 b,u64 r[4]){ u64 a0=(u64)a,a1=(u64)(a>>64),b0=(u64)b,b1=(u64)(b>>64); u128 p00=(u128)a0*b0,p01=(u128)a0*b1,p10=(u128)a1*b0,p11=(u128)a1*b1;
  u128 mid=(p00>>64)+(u64)p01+(u64)p10; r[0]=(u64)p00; r[1]=(u64)mid; u128 hi=p11+(p01>>64)+(p10>>64)+(mid>>64); r[2]=(u64)hi; r[3]=(u64)(hi>>64); }
static int cmp(u128 a,u128 b,u128 c,u128 d){ u64 x[4],y[4]; mul(a,b,x); mul(c,d,y); for(int i=3;i>=0;i--) if(x[i]!=y[i]) return x[i]>y[i]?1:-1; return 0; }
/* graph */
static int nsr, sr[64][4];            /* same-ray factor: u v c o */
static int nk, kk[64][4];             /* K factor: group t, vertex v, coefficients (absent, present) */
static long graphs=0,bad1=0,bad2=0,nontriv1=0,nontriv2=0; static double best1=0,best2=0; static char bestg2[900], bestg1[900];
static int nrho=0,crho[12],kvr[12][3][3][3];     /* classes of (r_a,r_b,r_c), their sizes, k_v on them; used by the control "unpinned" only */
static void classes(void){ int key[12][3]; for(int b=0;b<12;b++) for(int c=0;c<12;c++){ int r[3]={0,b,c},q[3],n=0; for(int x=0;x<3;x++)for(int y=x+1;y<3;y++) q[n++]= r[x]==r[y]?0:(r[x]/4!=r[y]/4?1:2);
    int j=0; while(j<nrho&&memcmp(key[j],q,sizeof q)) j++; if(j<nrho){ crho[j]++; continue; } memcpy(key[nrho],q,sizeof q); crho[nrho]=1;
    for(int v0=0;v0<3;v0++)for(int v1=0;v1<3;v1++)for(int v2=0;v2<3;v2++){ int v[3]={v0,v1,v2},sum=0; for(int z=0;z<12;z++){ int f=1; for(int t=0;t<3;t++) f*= v[t]==0?1:(v[t]==1?(z==r[t]?2:(z/4!=r[t]/4)):(z==r[t])); sum+=f; } kvr[nrho][v0][v1][v2]=sum; }
    nrho++; } }
static void describe(char*s){ s+=sprintf(s,"same-ray"); for(int i=0;i<nsr;i++) s+=sprintf(s," %d%d:%d+%dI",sr[i][0],sr[i][1],sr[i][2],sr[i][3]); s+=sprintf(s," | K"); for(int i=0;i<nk;i++) s+=sprintf(s," %d->%d:%d+%dK",kk[i][0],kk[i][1],kk[i][2],kk[i][3]); }
static void test(void){
  static u128 pw[MAXP],q[MAXP]; graphs++; memset(pw,0,sizeof(u128)*NP); { int p[6]; for(int i=0;i<NV;i++)p[i]=i; pw[find_part(p)]=1; }
  for(int e=0;e<nsr;e++){ memset(q,0,sizeof(u128)*NP); for(int i=0;i<NP;i++) if(pw[i]){ q[i]+=pw[i]*sr[e][2]; q[jn[i][sr[e][0]][sr[e][1]]]+=pw[i]*sr[e][3]; } memcpy(pw,q,sizeof(u128)*NP); }
  /* state: star bits + 8*link bits + 64*n */
  static u128 tot[192]; memset(tot,0,sizeof tot); u128 EN[3]={0,0,0};
  for(int rho=0;rho<(BRK==2?nrho:1);rho++) for(int i=0;i<NP;i++) if(pw[i]){
    static u128 st[192],nx[192]; memset(st,0,sizeof st); st[0]=BRK==2?pw[i]*crho[rho]:pw[i]; u128 cw[6],cn[6][3]; int nc=0;
    for(int c=0;c<NV;c++){ int has=0; for(int v=0;v<NV;v++) if(part[i][v]==c) has=1; if(!has) break;
      u128 A[3][3]; for(int t=0;t<3;t++){ u128 a0=1,a1=0,a2=0; if(part[i][t]==c){a0=0;a2=1;}
        for(int k=0;k<nk;k++) if(kk[k][0]==t&&part[i][kk[k][1]]==c){ u128 x=kk[k][2],y=kk[k][3]; u128 b0=a0*x,b1=a1*x+(a0+a1)*y,b2=a2*x+(2*a1+2*a2)*y; a0=b0;a1=b1;a2=b2; }
        A[t][0]=a0;A[t][1]=a1;A[t][2]=a2; }
      memset(nx,0,sizeof nx); cw[nc]=0; for(int p=0;p<3;p++)cn[nc][p]=0;
      for(int v0=0;v0<3;v0++)for(int v1=0;v1<3;v1++)for(int v2=0;v2<3;v2++){ u128 w=A[0][v0]*A[1][v1]*A[2][v2]; if(!w) continue; int v[3]={v0,v1,v2},l=0,g=0; for(int t=0;t<3;t++){l+=v[t]==1;g+=v[t]==2;}
        w*= g? (u128)(1<<l) : (l? (u128)((1<<l)+8):(u128)12);
        if(BRK==1&&g){ u128 f=(u128)(l+g); w*=f*f*f; }
        if(BRK==2) w=A[0][v0]*A[1][v1]*A[2][v2]*kvr[rho][v0][v1][v2];
        cw[nc]+=w; int star=0,link=0,n=0; if(l+g>=2){ n=g>0; if(l+g==3) for(int t=0;t<3;t++) if(v[t]==2) star|=1<<t; if(l==1&&g==1){ int p= v[2]==0?0:(v[1]==0?1:2); link=1<<p; cn[nc][p]+=w; } }
        for(int s=0;s<192;s++) if(st[s]){ int m=s/64+n; if(m>2)m=2; nx[((s&63)|star|(link<<3))+64*m]+=st[s]*w; } }
      memcpy(st,nx,sizeof st); nc++; }
    for(int s=0;s<192;s++) tot[s]+=st[s];
    for(int p=0;p<3;p++) for(int c=0;c<nc;c++){ u128 w=pw[i]*cn[c][p]; for(int d=0;d<nc;d++) if(d!=c) w*=cw[d]; EN[p]+=w; } }
  u128 Z=0,PL=0; for(int s=0;s<192;s++){ Z+=tot[s]; if(s>=64) PL+=tot[s]; }
  if(DUMP){ char s[900]; describe(s); printf("G %s\nV %.17g",s,(double)PL/(double)Z); for(int t=0;t<3;t++){ u128 a=0,ab=0; for(int s=0;s<192;s++) if(s>>t&1){ a+=tot[s]; if((s&7)&~(1<<t)) ab+=tot[s]; } printf(" %.17g %.17g",(double)a/(double)Z,(double)ab/(double)Z); }
    for(int p=0;p<3;p++){ u128 k1=0,k2=0; for(int s=0;s<192;s++) if(s>>(3+p)&1){ if(s/64==1)k1+=tot[s]; if(s/64==2)k2+=tot[s]; } printf(" %.17g %.17g %.17g",(double)k1/(double)Z,(double)k2/(double)Z,(double)EN[p]/(double)Z); } printf("\n"); }
  for(int t=0;t<3;t++){ u128 a=0,b=0,ab=0; for(int s=0;s<192;s++){ int x=s>>t&1,y=((s&7)&~(1<<t))!=0; if(x)a+=tot[s]; if(y)b+=tot[s]; if(x&&y)ab+=tot[s]; }
    if(a&&b){ nontriv1++; int c=cmp(ab,Z,a,b); double r=(double)a*(double)b/((double)ab*(double)Z+1e-300); if(r>best1&&r<0.9999999999){best1=r; describe(bestg1);} if(c<0){ bad1++; if(bad1<4){ char s[900]; describe(s); printf("   violated Lemma 6 (1), t=%d: %s\n",t,s);} } } }
  for(int p=0;p<3;p++){ u128 k1=0,k2=0; for(int s=0;s<192;s++) if(s>>(3+p)&1){ if(s/64==1)k1+=tot[s]; if(s/64==2)k2+=tot[s]; }
    if(BRK==2) EN[p]=k1+k2;
    if(EN[p]<k1){ printf("   internal error\n"); bad2++; }
    if(k2){ nontriv2++; int c=cmp(Z-PL,k2,PL,k1), c2=cmp(Z-PL,EN[p]-k1,PL,k1); double r=(double)(Z-PL)*(double)(EN[p]-k1)/((double)PL*(double)k1); if(r>best2){best2=r; describe(bestg2);} if(c>0||c2>0){ bad2++; if(bad2<4){ char s[900]; describe(s); printf("   violated Lemma 6 (2), pair %d: %s\n",p,s);} } } } }
static void SR(int u,int v,int c,int o){ sr[nsr][0]=u;sr[nsr][1]=v;sr[nsr][2]=c;sr[nsr][3]=o;nsr++; }
static void KE(int t,int v,int z,int y){ kk[nk][0]=t;kk[nk][1]=v;kk[nk][2]=z;kk[nk][3]=y;nk++; }
/* bundles; u<v, u is a near terminal */
static void bundle(int u,int v,int type){ switch(type){ case 0: break;
  case 1: KE(u,v,0,1); break;                                   /* (2,1,0) */
  case 2: KE(u,v,0,1); KE(u,v,0,1); break;                      /* two parallel (2,1,0) */
  case 3: KE(u,v,0,1); SR(u,v,1,5); break;                      /* z=0, x=12y: (12,1,0) */
  case 4: KE(u,v,1,1); break;                                   /* x+z=2y: (3,2,1) */
  case 5: KE(u,v,1,30); break;                                  /* x+z=2y, nearly (2,1,0) */
  case 6: SR(u,v,1,1); break;                                   /* y=z: (2,1,1) */
  case 7: SR(u,v,1,40); break;                                  /* y=z, strong */
  case 8: SR(u,v,0,1); break;                                   /* (1,0,0) */
  case 9: KE(u,v,1,1); KE(u,v,1,1); break;                      /* two parallel (3,2,1) */
  case 10: if(v<3) KE(v,u,0,1); else {KE(u,v,0,1);KE(u,v,1,1);} break;   /* edge between near terminals counted for the other one */
  case 11: if(v<3){ KE(u,v,0,1); KE(v,u,0,1);} else {KE(u,v,1,1);SR(u,v,1,3);} break; } }
static u64 seed; static u64 rnd(void){ seed^=seed<<13; seed^=seed>>7; seed^=seed<<17; return seed; }
int main(int c,char**v){ if(c<2) return 2;
  NV=atoi(v[1]); if(!strcmp(v[c-1],"break")){ BRK=1; c--; } if(!strcmp(v[c-1],"unpinned")){ BRK=2; classes(); c--; } if(!strcmp(v[c-1],"dump")){ DUMP=1; c--; }   /* dump: print the probabilities, for a comparison with pinned_law_by_rays.py */
  int p[6]={0}; NP=0; gen(1,p,0); for(int i=0;i<NP;i++)for(int a=0;a<NV;a++)for(int b=0;b<NV;b++){ int q[6]; memcpy(q,part[i],sizeof q); int x=q[a],y=q[b]; for(int j=0;j<NV;j++) if(q[j]==y)q[j]=x; canon(q); jn[i][a][b]=find_part(q); }
  int pr[15][2],np=0,nh=0; for(int a=0;a<3;a++)for(int b=a+1;b<NV;b++){pr[np][0]=a;pr[np][1]=b;np++;} int hp[3][2]; for(int a=3;a<NV;a++)for(int b=a+1;b<NV;b++){hp[nh][0]=a;hp[nh][1]=b;nh++;}
  static const int hw[4][2]={{1,0},{1,1},{1,40},{0,1}};
  if(c>=3&&!strcmp(v[2],"random")){ long N=atol(v[3]); seed=(u64)atol(v[4])*2654435761u+88172645463325252ull;
    for(long g=0;g<N;g++){ nsr=nk=0; int dens=1+rnd()%4; for(int i=0;i<np;i++) if((int)(rnd()%5)<dens) bundle(pr[i][0],pr[i][1],1+(int)(rnd()%11)); for(int i=0;i<nh;i++){ int k=rnd()%4; if(k==3&&rnd()%3)k=2; if(k) SR(hp[i][0],hp[i][1],hw[k][0],k==1?1+(int)(rnd()%6):hw[k][1]); } if(nk+nsr>17) continue; test(); }
  } else { int list[12],nl=0; if(NV==4){ for(int i=0;i<12;i++) if(i!=9) list[nl++]=i; } else { const char*w=c>2?v[2]:"A"; int A[4]={0,1,4,7},B[4]={0,1,2,3},C[4]={0,1,5,6}; int*l=*w=='A'?A:*w=='B'?B:C; for(int i=0;i<4;i++) list[nl++]=l[i]; }
    long T=1; for(int i=0;i<np;i++) T*=nl; int H= nh?3:1;
    for(long x=0;x<T;x++) for(int k=0;k<H;k++){ nsr=nk=0; long y=x; int d[15]; for(int i=0;i<np;i++){ d[i]=list[y%nl]; y/=nl; }
      /* swapping the two hidden vertices is a symmetry */
      if(NV==5){ int s=0; for(int t=0;t<3&&!s;t++){ int a=d[ t==0?2: t==1?5:7 ], b=d[ t==0?3: t==1?6:8 ]; s=a-b; } if(s<0) continue; }
      for(int i=0;i<np;i++) bundle(pr[i][0],pr[i][1],d[i]); for(int i=0;i<nh;i++) if(k) SR(hp[i][0],hp[i][1],hw[k][0],hw[k][1]); test(); } }
  printf("%d vertices: %ld graphs; (1) nontrivial %ld, violations %ld, largest ratio below 1: %.8f; (2) nontrivial %ld, violations %ld, largest ratio %.8f\n",NV,graphs,nontriv1,bad1,best1,nontriv2,bad2,best2);
  printf("   nearest to equality in (1): %s\n   nearest to equality in (2): %s\n",bestg1,bestg2);
  printf("RESULT: %s\n",(bad1||bad2)?"FAILED":"as stated"); return (bad1||bad2)?1:0; }
