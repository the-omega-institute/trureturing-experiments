/* Second reader, part 2: exhaustive search for a counterexample to Lemma 8 of the note (and to Lemma 12 of the four-switch note).
 *
 * Model.  Vertices 0..m, vertex 0 is the pinned terminal a (after the blocks of R have been contracted every small graph is of this form).
 * Same-ray edges uv carry integer weights (closed 1, open w_uv).  Vertex v>0 carries h_v hosts of a, i.e. K(o,.)^h = K+(2^h-2)I,
 * which is a ghost edge 0v of weight 2^h-1 together with the cluster factor 9.   Weight of a configuration:
 *      prod of open weights * prod over clusters not containing 0 of kappa,  kappa = 9 if the cluster has a host, else 12.
 * mode 0 (Lemma 12): no pinning, no hosts, kappa = 12 for every cluster.
 *
 * For every unordered pair i,k and the law given i not connected to k, S = cluster of i, T = cluster of k:
 *      Cov(f(S),g(S)) >= 0,  Cov(f(T),g(T)) >= 0,  Cov(f(S),g(T)) <= 0      for ALL increasing 0/1 functions f, g
 * (all up-sets of the Boolean lattice, 20 for three free vertices, 168 for four).  Every increasing function is a positive combination
 * of these.  Exact: weights in unsigned __int128, products compared in 256 bits.
 *
 * usage:  a.out mode m levels...     weights of the same-ray edges run over the levels, h_v over 0,1,2 (mode 1)
 *         a.out mode m random N seed      random weights
 * option last argument "break": kappa of a cluster with a host is set to 60 in place of 9  (must give violations)
 * Last line: RESULT: as stated / RESULT: FAILED
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
#define MAXP 203
static int m, NV, NP, part[MAXP][6], jn[MAXP][6][6];
static int find_part(int *p){ for(int i=0;i<NP;i++) if(!memcmp(part[i],p,sizeof(int)*NV)) return i; return -1; }
static void gen(int i,int *p,int mx){ if(i==NV){ memcpy(part[NP++],p,sizeof(int)*NV); return;} for(int c=0;c<=mx+1;c++){ p[i]=c; gen(i+1,p,c>mx?c:mx);} }
static void canon(int *p){ int s[6]; int n=0; for(int i=0;i<6;i++) s[i]=-1; for(int i=0;i<NV;i++){ if(s[p[i]]<0) s[p[i]]=n++; p[i]=s[p[i]]; } }
/* compare a*b with c*d exactly: sign of a*b-c*d */
static void mul(u128 a,u128 b,u64 r[4]){ u64 a0=(u64)a,a1=(u64)(a>>64),b0=(u64)b,b1=(u64)(b>>64); u128 p00=(u128)a0*b0,p01=(u128)a0*b1,p10=(u128)a1*b0,p11=(u128)a1*b1;
  u128 mid=(p00>>64)+(u64)p01+(u64)p10; r[0]=(u64)p00; r[1]=(u64)mid; u128 hi=p11+(p01>>64)+(p10>>64)+(mid>>64); r[2]=(u64)hi; r[3]=(u64)(hi>>64); }
static int cmp(u128 a,u128 b,u128 c,u128 d){ u64 x[4],y[4]; mul(a,b,x); mul(c,d,y); for(int i=3;i>=0;i--) if(x[i]!=y[i]) return x[i]>y[i]?1:-1; return 0; }
static int nup, upm[200]; static int dim;                    /* up-sets of subsets of {0..dim-1} as bit masks over 2^dim points */
static void ups(void){ int n=1<<dim; nup=0; for(long s=0;s<(1L<<n);s++){ int ok=1; for(int x=0;x<n&&ok;x++) if(s>>x&1) for(int b=0;b<dim;b++) if(!(s>>(x|1<<b)&1)){ok=0;break;} if(ok) upm[nup++]=(int)s; } }
static long toobig=0, graphs=0, tests=0, bad=0, eq=0; 
static int mode, w[6][6], h[6], KH=9;
static u128 pw[MAXP];
static void show(const char*t,int i,int k,int f,int g){ if(bad<6){ printf("   violated %s  i=%d k=%d f=%x g=%x  weights",t,i,k,f,g); for(int a=0;a<NV;a++)for(int b=a+1;b<NV;b++)printf(" %d",w[a][b]); printf(" hosts"); for(int a=0;a<NV;a++)printf(" %d",h[a]); printf("\n"); } bad++; }
static void test(void){
  static u128 q[MAXP]; double sz=1; for(int a=0;a<NV;a++){ sz*=12; for(int b=a+1;b<NV;b++) sz*=1.0+w[a][b]; if(h[a]) sz*=1<<h[a]; } if(sz>3e38){ toobig++; return; }   /* sums must fit in 128 bits */
  graphs++;
  for(int i=0;i<NP;i++) pw[i]=0;
  { int p[6]; for(int i=0;i<NV;i++)p[i]=i; pw[find_part(p)]=1; }
  for(int a=0;a<NV;a++) for(int b=a+1;b<NV;b++) for(int r=0;r<2;r++){
    u64 o = r? ((mode&&a==0&&h[b])? (1u<<h[b])-1 : 0) : (u64)w[a][b]; if(!o) continue;
    memcpy(q,pw,sizeof(u128)*NP); for(int i=0;i<NP;i++) if(q[i]) pw[jn[i][a][b]]+=q[i]*o; }
  for(int i=0;i<NP;i++) if(pw[i]) for(int c=0;c<NV;c++){ int has=0,hh=0,h0=0; for(int v=0;v<NV;v++) if(part[i][v]==c){has=1; if(h[v])hh=1; if(v==0)h0=1;} if(!has)break; if(mode&&h0)continue; pw[i]*= (mode&&hh)?KH:12; }
  int full=1<<dim;
  for(int i=0;i<NV;i++) for(int k=i+1;k<NV;k++){
    int fr[6],nf=0; for(int v=0;v<NV;v++) if(v!=i&&v!=k) fr[nf++]=v;
    static u128 J[16][16]; memset(J,0,sizeof J); u128 Z=0;
    for(int p=0;p<NP;p++) if(pw[p]&&part[p][i]!=part[p][k]){ int s=0,t=0; for(int j=0;j<nf;j++){ if(part[p][fr[j]]==part[p][i])s|=1<<j; if(part[p][fr[j]]==part[p][k])t|=1<<j; } J[s][t]+=pw[p]; Z+=pw[p]; }
    if(!Z) continue;
    static u128 MS[16],MT[16],ES[200],ET[200],R[200][16];
    for(int s=0;s<full;s++){ MS[s]=MT[s]=0; for(int t=0;t<full;t++){ MS[s]+=J[s][t]; MT[s]+=J[t][s]; } }
    for(int f=0;f<nup;f++){ ES[f]=ET[f]=0; for(int s=0;s<full;s++) if(upm[f]>>s&1){ ES[f]+=MS[s]; ET[f]+=MT[s]; } for(int t=0;t<full;t++){ R[f][t]=0; for(int s=0;s<full;s++) if(upm[f]>>s&1) R[f][t]+=J[s][t]; } }
    for(int f=0;f<nup;f++) for(int g=0;g<nup;g++){
      u128 e; int c;
      if(g>=f){ e=0; for(int s=0;s<full;s++) if((upm[f]&upm[g])>>s&1) e+=MS[s]; c=cmp(e,Z,ES[f],ES[g]); tests++; if(c<0) show("S,S",i,k,upm[f],upm[g]); eq+=c==0;
                e=0; for(int s=0;s<full;s++) if((upm[f]&upm[g])>>s&1) e+=MT[s]; c=cmp(e,Z,ET[f],ET[g]); tests++; if(c<0) show("T,T",i,k,upm[f],upm[g]); eq+=c==0; }
      e=0; for(int t=0;t<full;t++) if(upm[g]>>t&1) e+=R[f][t]; c=cmp(e,Z,ES[f],ET[g]); tests++; if(c>0) show("S,T",i,k,upm[f],upm[g]); eq+=c==0;
    } } }
static u64 st; static u64 rnd(void){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
int main(int c,char**v){
  if(c<4) return 2;
  mode=atoi(v[1]); m=atoi(v[2]); NV=m+1; dim=NV-2; if(!strcmp(v[c-1],"break")){ KH=60; c--; }
  int p[6]={0}; NP=0; gen(1,p,0);
  for(int i=0;i<NP;i++) for(int a=0;a<NV;a++) for(int b=0;b<NV;b++){ int q[6]; memcpy(q,part[i],sizeof q); int x=q[a],y=q[b]; for(int j=0;j<NV;j++) if(q[j]==y) q[j]=x; canon(q); jn[i][a][b]=find_part(q); }
  ups(); int ne=NV*(NV-1)/2;
  if(!strcmp(v[3],"random")){ long N=atol(v[4]); st=(u64)atol(v[5])*2654435761u+88172645463325252ull; static const int lev[]={0,0,0,1,1,2,3,5,9,20,60,200,1000};
    for(long n=0;n<N;n++){ for(int a=0;a<NV;a++)for(int b=a+1;b<NV;b++) w[a][b]=lev[rnd()%13]; for(int a=1;a<NV;a++) h[a]=mode?(int)(rnd()%4):0; test(); }
  } else { int L=c-3, lev[8]; for(int i=0;i<L;i++) lev[i]=atoi(v[3+i]); long tot=1; for(int i=0;i<ne;i++) tot*=L; long hp=1; if(mode) for(int i=1;i<NV;i++) hp*=3;
    for(long x=0;x<tot;x++){ long y=x; for(int a=0;a<NV;a++)for(int b=a+1;b<NV;b++){ w[a][b]=lev[y%L]; y/=L; }
      for(long z=0;z<hp;z++){ long u=z; int sorted=1; for(int a=1;a<NV;a++){ h[a]=u%3; u/=3; if(!mode)h[a]=0; } if(mode) for(int a=1;a<m;a++) if(h[a]>h[a+1]) sorted=0; if(sorted) test(); } } }   /* hosts sorted: the vertices 1..m are interchangeable */
  printf("mode %d, %d vertices, %d up-sets: %ld graphs, %ld covariances, %ld exact equalities, %ld violations, %ld graphs left out (128 bits)\n",mode,NV,nup,graphs,tests,eq,bad,toobig);
  printf("RESULT: %s\n",bad?"FAILED":"as stated"); return bad?1:0; }
