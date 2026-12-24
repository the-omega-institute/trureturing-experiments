// exact check of C1, F1, F2 on the "remaining class" of simple graphs with m internal vertices + 3 terminals:
// terminals pairwise non-adjacent, each terminal adjacent to >=2 internal vertices, every internal vertex degree >=3.
// internal graph up to isomorphism; terminal neighbourhoods as a multiset (S3 symmetry). exact __int128 arithmetic.
// usage: <program> m shard nshards
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef __int128 i128;
static int m,NEI,eu[64],ev[64];
static int perms[5040][8],nperm=0;
static void genperm(int*a,int k){ if(k==m){memcpy(perms[nperm++],a,sizeof(int)*m);return;} for(int i=k;i<m;i++){int t=a[k];a[k]=a[i];a[i]=t;genperm(a,k+1);t=a[k];a[k]=a[i];a[i]=t;}}
static int eidx[8][8];
static int canon(int g){int best=g;for(int p=0;p<nperm;p++){int h=0;for(int e=0;e<NEI;e++)if(g>>e&1){int a=perms[p][eu[e]],b=perms[p][ev[e]];h|=1<<eidx[a][b];}if(h<best)best=h;}return best;}
static int findp(int*p,int x){while(p[x]!=x){p[x]=p[p[x]];x=p[x];}return x;}
static void pr128(i128 x){ if(x<0){putchar('-');x=-x;} char b[64];int n=0; if(x==0)b[n++]='0'; while(x>0){b[n++]='0'+(int)(x%10);x/=10;} while(n)putchar(b[--n]); }
int main(int argc,char**argv){
  m=atoi(argv[1]);int shard=atoi(argv[2]),nsh=atoi(argv[3]);
  NEI=0;for(int u=0;u<m;u++)for(int v=u+1;v<m;v++){eidx[u][v]=eidx[v][u]=NEI;eu[NEI]=u;ev[NEI]=v;NEI++;}
  int a[8];for(int i=0;i<m;i++)a[i]=i;genperm(a,0);
  int ng=1<<NEI; int *cls=malloc(sizeof(int)*ng); int ncls=0;
  for(int g=0;g<ng;g++) if(canon(g)==g) cls[ncls++]=g;
  fprintf(stderr,"m=%d iso classes %d\n",m,ncls);
  int subs[256],ns=0; for(int S=0;S<(1<<m);S++) if(__builtin_popcount(S)>=2) subs[ns++]=S;
  int n=m+3, MI=1<<m;
  // per internal subset Y and terminal subset S (bitmask over 3 terminals): z value and connectivity pattern of S
  static int64_t zv[8][256]; static int cp[8][256];
  long checked=0,negC1=0,negF1=0,negF2=0,tightC1=0; double minC1=1e9;
  int gid=0;
  for(int ci=0;ci<ncls;ci++){
   int g=cls[ci];
   for(int i1=0;i1<ns;i1++)for(int i2=i1;i2<ns;i2++)for(int i3=i2;i3<ns;i3++){
    if((gid++)%nsh!=shard) continue;
    int NA=subs[i1],NB=subs[i2],NC=subs[i3];
    // degree check
    int ok=1; for(int v=0;v<m&&ok;v++){int d=0;for(int w=0;w<m;w++) if(w!=v && (g>>eidx[v][w]&1)) d++; d+=(NA>>v&1)+(NB>>v&1)+(NC>>v&1); if(d<3) ok=0;}
    if(!ok) continue;
    int Nt[3]={NA,NB,NC};
    // vertices: 0..2 terminals, 3..3+m-1 internal
    for(int S=0;S<8;S++) for(int Y=0;Y<MI;Y++){
      int p[16];for(int i=0;i<n;i++)p[i]=i; int e=0;
      for(int ee=0;ee<NEI;ee++) if((g>>ee&1)&&(Y>>eu[ee]&1)&&(Y>>ev[ee]&1)){e++;int x=findp(p,3+eu[ee]),y=findp(p,3+ev[ee]);if(x!=y)p[x]=y;}
      for(int t=0;t<3;t++) if(S>>t&1) for(int v=0;v<m;v++) if((Nt[t]>>v&1)&&(Y>>v&1)){e++;int x=findp(p,t),y=findp(p,3+v);if(x!=y)p[x]=y;}
      int k=0; for(int v=0;v<m;v++) if(Y>>v&1) if(findp(p,3+v)==3+v) k++;
      for(int t=0;t<3;t++) if(S>>t&1) if(findp(p,t)==t) k++;
      zv[S][Y]=(int64_t)1<<(e+2*k);
      int c=0; // pattern code for S: for |S|>=2 record which pairs connected
      if((S&3)==3 && findp(p,0)==findp(p,1)) c|=1;
      if((S&5)==5 && findp(p,0)==findp(p,2)) c|=2;
      if((S&6)==6 && findp(p,1)==findp(p,2)) c|=4;
      cp[S][Y]=c;
    }
    // subset convolution helpers
    i128 conv0[256]; // (Z * Z)(W) for no-terminal classes
    for(int W=0;W<MI;W++){i128 s=0;int Y=W;while(1){s+=(i128)zv[0][Y]*zv[0][W^Y];if(Y==0)break;Y=(Y-1)&W;}conv0[W]=s;}
    i128 a_=0,b_[3]={0,0,0},t_=0,c_[3]={0,0,0},g_[3]={0,0,0},k_=0;
    int full=MI-1;
    // all same colour: class0 = T + Y0, others no terminals
    for(int Y=0;Y<MI;Y++){ i128 w=(i128)zv[7][Y]*conv0[full^Y]; int c=cp[7][Y];
      if(c==7) a_+=w; else if(c==1) b_[0]+=w; else if(c==2) b_[1]+=w; else if(c==4) b_[2]+=w; else if(c==0) t_+=w; else {fprintf(stderr,"bad pattern\n");return 1;} }
    // two same: pair (x,y) in class0, z in class1, class2 free
    int pairS[3]={3,5,6},zS[3]={4,2,1},pbit[3]={1,2,4};
    for(int pi=0;pi<3;pi++){
      i128 cz[256]; for(int W=0;W<MI;W++){i128 s=0;int Y=W;while(1){s+=(i128)zv[zS[pi]][Y]*zv[0][W^Y];if(Y==0)break;Y=(Y-1)&W;}cz[W]=s;}
      for(int Y=0;Y<MI;Y++){ i128 w=(i128)zv[pairS[pi]][Y]*cz[full^Y]; if(cp[pairS[pi]][Y]&pbit[pi]) c_[pi]+=w; else g_[pi]+=w; }
    }
    { i128 cbc[256]; for(int W=0;W<MI;W++){i128 s=0;int Y=W;while(1){s+=(i128)zv[2][Y]*zv[4][W^Y];if(Y==0)break;Y=(Y-1)&W;}cbc[W]=s;}
      for(int Y=0;Y<MI;Y++) k_+=(i128)zv[1][Y]*cbc[full^Y]; }
    // symmetry factors: all-same x3 colours, two-same x6, all-diff x6
    i128 A=3*a_,Bs=3*(b_[0]+b_[1]+b_[2]),T=3*t_,Cs=6*(c_[0]+c_[1]+c_[2]),Gs=6*(g_[0]+g_[1]+g_[2]),K=6*k_;
    i128 C1=24*A+30*Bs-12*T+2*Cs+5*Gs-9*K, F1=8*A+Gs-2*T-2*K, F2=2*Cs+2*Gs-4*Bs-6*T-3*K;
    if(C1!=3*F1+F2+34*Bs){fprintf(stderr,"identity fail\n");return 1;}
    checked++;
    if(getenv("DUMP")){printf("G %d %d %d %d ",g,NA,NB,NC);pr128(A);printf(" ");pr128(Bs);printf(" ");pr128(T);printf(" ");pr128(Cs);printf(" ");pr128(Gs);printf(" ");pr128(K);printf("\n");}
    if(C1<0){negC1++; printf("NEG C1 g=%d NA=%d NB=%d NC=%d C1=",g,NA,NB,NC);pr128(C1);printf("\n");}
    if(F1<0){negF1++; if(negF1<=5){printf("NEG F1 g=%d NA=%d NB=%d NC=%d\n",g,NA,NB,NC);}}
    if(F2<0){negF2++; if(negF2<=5){printf("NEG F2 g=%d NA=%d NB=%d NC=%d\n",g,NA,NB,NC);}}
    if(C1==0) tightC1++;
    i128 Zt=A+Bs+T+Cs+Gs+K; double r=(double)C1/(double)Zt; if(r<minC1)minC1=r;
   }
  }
  printf("DONE m=%d shard %d/%d checked %ld negC1 %ld negF1 %ld negF2 %ld tightC1 %ld min(120D) %.6g\n",m,shard,nsh,checked,negC1,negF1,negF2,tightC1,minC1);
  return 0;
}
