/* Integer-only certificate that no word of the lag-363 original observation window has every
   7-window holding at most KMAX=4 points (L=1458, w=59, c=3).
   Usage: k4cert C KMAX DEN Z DELTA d:Y ...      (all integers; duals scaled by DEN)
   Env:   STOP_ON_NEG=1  stop part 1 at the first block with negative slack (control runs)
          DUMP=path      write the candidate blocks (slack<=DELTA) to path
   Part 1: enumerate every block 0=b0<b1<... with consecutive gaps in 1..6, at most 59 points,
           internal pair counts a(d)<=A(d) for every d, and at most KMAX points in every 7-window.
           slack(B) = sum_d Y_d a_B(d) + Z*[B contains 4 consecutive integers] - DEN*(2*short(B)-|B|).
   Part 2: all multisets of candidates with exact short profile A(1..6), 59 points, internal pairs
           <=3 on every lag 7..363 and at most 3 blocks containing 4 consecutive integers.
   Part 3: positive control: a multiset built greedily from slack-0 candidates is given as target;
           the same search must find at least one multiset.
   Exit 0 iff min slack>=0, Delta matches, part 2 finds 0, part 3 finds >=1, identity holds.      */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 64
#define MAXD 364
static int A[MAXD], Y[MAXD]; static int ZR4, DEN, DELTA, KMAX;
static int p[MAXN], n, ac[MAXD];
static long long nodes=0, negs=0, minslack=1LL<<60, bysize[MAXN+1]; static int maxdiam=0, maxn=0, stop_on_neg=0;
typedef struct { int n; int pt[MAXN]; short a[MAXD]; int r4; int slack; } Cand;
static Cand *cand; static int ncand=0, capc=0;
static int has_r4(void){ for(int i=0;i+3<n;i++) if(p[i+3]-p[i]==3) return 1; return 0; }
static int stopped=0;
static void dfs(long long lhs,int shrt){
  if(stopped) return;
  nodes++; bysize[n]++;
  if(p[n-1]>maxdiam) maxdiam=p[n-1]; if(n>maxn) maxn=n;
  int r4=has_r4();
  long long sl=lhs+(long long)ZR4*r4-(long long)DEN*(2*shrt-n);
  if(sl<minslack) minslack=sl;
  if(sl<0){ negs++; if(stop_on_neg){ stopped=1; return; } }
  if(sl<=DELTA){ if(ncand==capc){ capc=capc?2*capc:1024; cand=realloc(cand,sizeof(Cand)*capc);} Cand*c=&cand[ncand++]; c->n=n; memcpy(c->pt,p,sizeof(int)*n); memset(c->a,0,sizeof c->a);
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) c->a[p[j]-p[i]]++; c->r4=r4; c->slack=(int)sl; }
  if(n==59) return;
  int last=p[n-1];
  for(int g=1;g<=6;g++){
    int q=last+g, ok=1, in7=1; long long dl=0; int ds=0;
    if(q>=MAXD){ fprintf(stderr,"diameter overflow\n"); exit(2); }
    for(int k=0;k<n;k++){ int d=q-p[k]; if(++ac[d]>A[d]) ok=0; dl+=Y[d]; if(d<=6){ ds++; in7++; } }
    if(ok && in7<=KMAX){ p[n++]=q; dfs(lhs+dl,shrt+ds); n--; }
    for(int k=0;k<n;k++) ac[q-p[k]]--;
  }
}
static int tgt[7], tgtpts; static int rem[7], usedw[MAXD], nr4, pts; static long long msnodes, nsol, idfail;
static int *order, *maxc; static long long (*suf)[7];
static void search(int i,int waste){
  msnodes++;
  if(pts==tgtpts){
    for(int d=1;d<=6;d++) if(rem[d]) return;
    nsol++;
    long long un=0; for(int d=7;d<MAXD;d++) un+=(long long)Y[d]*(3-usedw[d]); un+=(long long)ZR4*(3-nr4);
    if(waste+un!=DELTA) idfail++;
    return;
  }
  if(i==ncand) return;
  for(int d=1;d<=6;d++) if(suf[i][d]<rem[d]) return;
  Cand*c=&cand[order[i]];
  int mc=maxc[order[i]];
  for(int d=1;d<=6;d++) if(c->a[d]){ int t=rem[d]/c->a[d]; if(t<mc) mc=t; }
  { int t=(tgtpts-pts)/c->n; if(t<mc) mc=t; }
  if(c->slack>0){ int t=(DELTA-waste)/c->slack; if(t<mc) mc=t; }
  for(int d=7;d<MAXD;d++) if(c->a[d]){ int t=(3-usedw[d])/c->a[d]; if(t<mc) mc=t; }
  if(c->r4){ int t=3-nr4; if(t<mc) mc=t; }
  for(int k=mc;k>=0;k--){
    if(k){ for(int d=1;d<MAXD;d++) if(c->a[d]){ if(d<=6) rem[d]-=k*c->a[d]; else usedw[d]+=k*c->a[d]; } nr4+=k*c->r4; pts+=k*c->n; }
    search(i+1,waste+k*c->slack);
    if(k){ for(int d=1;d<MAXD;d++) if(c->a[d]){ if(d<=6) rem[d]+=k*c->a[d]; else usedw[d]-=k*c->a[d]; } nr4-=k*c->r4; pts-=k*c->n; }
  }
}
static void run_search(void){
  for(int d=1;d<=6;d++) rem[d]=tgt[d]; memset(usedw,0,sizeof usedw); nr4=0; pts=0; msnodes=0; nsol=0; idfail=0;
  search(0,0);
}
static int cmpn(const void*x,const void*y){ const Cand*a=&cand[*(const int*)x],*b=&cand[*(const int*)y]; if(b->n!=a->n) return b->n-a->n; return a->slack-b->slack; }
int main(int argc,char**argv){
  if(argc<6){ fprintf(stderr,"usage\n"); return 2; }
  int C=atoi(argv[1]); KMAX=atoi(argv[2]); DEN=atoi(argv[3]); ZR4=atoi(argv[4]); DELTA=atoi(argv[5]);
  stop_on_neg=getenv("STOP_ON_NEG")!=NULL;
  for(int d=1;d<MAXD;d++){ A[d]= d<=6 ? C+4*(7-d) : C; Y[d]=0; }
  for(int i=6;i<argc;i++){ int d,y; if(sscanf(argv[i],"%d:%d",&d,&y)!=2||d<1||d>=MAXD){ fprintf(stderr,"bad dual %s\n",argv[i]); return 2; } Y[d]=y; }
  for(int d=7;d<MAXD;d++) if(Y[d]<0){ fprintf(stderr,"negative dual on inequality row %d\n",d); return 2; }
  if(ZR4<0){ fprintf(stderr,"negative Z\n"); return 2; }
  int w=56+C; long long shortsum=0; for(int d=1;d<=6;d++) shortsum+=A[d];
  long long obj=0; for(int d=1;d<MAXD;d++) obj+=(long long)A[d]*Y[d]; obj+=3LL*ZR4;
  long long need=(long long)DEN*(2*shortsum-w);
  printf("dual: objective %lld/%d need %lld/%d Delta %lld/%d (given %d)\n",obj,DEN,need,DEN,obj-need,DEN,DELTA);
  p[0]=0; n=1; memset(ac,0,sizeof ac);
  dfs(0,0);
  printf("part1: blocks %lld max_points %d max_diameter %d min_slack %lld negative %lld candidates %d%s\n",nodes,maxn,maxdiam,minslack,negs,ncand,stopped?" (stopped at first negative)":"");
  printf("part1 sizes:"); for(int k=1;k<=maxn;k++) printf(" %lld",bysize[k]); printf("\n");
  if(stopped) return 1;
  if(getenv("DUMP")){ FILE*f=fopen(getenv("DUMP"),"w"); for(int i=0;i<ncand;i++){ fprintf(f,"%d:",cand[i].slack); for(int k=0;k<cand[i].n;k++) fprintf(f," %d",cand[i].pt[k]); fprintf(f,"\n"); } fclose(f); }
  order=malloc(sizeof(int)*(ncand+1)); maxc=malloc(sizeof(int)*(ncand+1)); suf=malloc(sizeof(long long)*7*(ncand+1));
  for(int i=0;i<ncand;i++){ order[i]=i; maxc[i]=59/cand[i].n; }
  qsort(order,ncand,sizeof(int),cmpn);
  for(int d=1;d<=6;d++) suf[ncand][d]=0;
  for(int i=ncand-1;i>=0;i--){ Cand*c=&cand[order[i]]; int m=maxc[order[i]]; if(c->r4&&m>3) m=3;
    for(int d=7;d<MAXD;d++) if(c->a[d]){ int t=3/c->a[d]; if(t<m) m=t; }
    for(int d=1;d<=6;d++) suf[i][d]=suf[i+1][d]+(long long)m*c->a[d]; }
  for(int d=1;d<=6;d++) tgt[d]=A[d]; tgtpts=w;
  run_search();
  long long nsol_real=nsol, id_real=idfail, nodes_real=msnodes;
  printf("part2: search_nodes %lld multisets %lld identity_failures %lld\n",nodes_real,nsol_real,id_real);
  /* part 3: positive control */
  int prof[7]={0}, cnt=0, sl=0; int uw[MAXD]; memset(uw,0,sizeof uw); int r4c=0, nb=0;
  for(int ii=0;ii<ncand;ii++){ Cand*c=&cand[order[ii]]; if(c->slack!=0) continue;
    for(;;){ int ok=1; for(int d=7;d<MAXD;d++) if(c->a[d] && uw[d]+c->a[d]>3) ok=0; if(c->r4 && r4c>=3) ok=0; if(cnt+c->n>59) ok=0; if(!ok) break;
      for(int d=1;d<=6;d++) prof[d]+=c->a[d]; for(int d=7;d<MAXD;d++) uw[d]+=c->a[d]; r4c+=c->r4; cnt+=c->n; nb++; } }
  for(int d=1;d<=6;d++) tgt[d]=prof[d]; tgtpts=cnt;
  run_search();
  printf("part3: control target profile %d,%d,%d,%d,%d,%d points %d blocks %d -> multisets found %lld\n",prof[1],prof[2],prof[3],prof[4],prof[5],prof[6],cnt,nb,nsol);
  int ok = minslack>=0 && obj-need==DELTA && nsol_real==0 && id_real==0 && nsol>=1 && maxdiam<MAXD-1;
  printf("verdict: %s\n",ok?"no word with every 7-window <= KMAX points":"certificate FAILED");
  return ok?0:1;
}
