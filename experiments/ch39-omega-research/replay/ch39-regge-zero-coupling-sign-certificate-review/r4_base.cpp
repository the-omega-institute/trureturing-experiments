// 独立核对 4：用我自己的 w0（reader.h，从定义出发）核对作者存下的接受点与 log w0。
//   ./r4 base_points.f64 logw0.f64
#include "reader.h"
using namespace reader;
// 作者的边次序：0 AP,1 AB,2 AQ,3 AR,4 PB,5 PQ,6 PR,7 BQ,8 BR,9 QR
static const int MAPA[10]={5,6,0,4,9,2,7,3,8,1}; // 我的次序 PQ PR PA PB QR QA QB RA RB AB
int main(int argc,char**argv){ int bad=0; FILE*f=fopen(argv[1],"rb"),*g=fopen(argv[2],"rb"); if(!f||!g) return 2;
  double a[10],l; long n=0,undef=0,half=0; double mx=0,mref=0,sum=0; double lo[10],hi[10]; for(int k=0;k<10;k++){lo[k]=1e99;hi[k]=0;}
  double minChi=1e9,minR=1e9; long dup=0; double prev=-1;
  while(fread(a,8,10,f)==10&&fread(&l,8,1,g)==1){ long double q[10],r[10],w,w2; for(int k=0;k<10;k++) q[k]=a[MAPA[k]]; n++;
    if(!(q[PR]<=q[PQ])) half++; if(!logw0<long double>(q,1.5L,w)){ undef++; continue; } mx=std::max(mx,std::fabs((double)w-l)); sum+=(double)w; if(a[0]==prev) dup++; prev=a[0];
    // 反射 A<->B, Q<->R
    r[PQ]=q[PR];r[PR]=q[PQ];r[PA]=q[PB];r[PB]=q[PA];r[QR]=q[QR];r[QA]=q[RB];r[QB]=q[RA];r[RA]=q[QB];r[RB]=q[QA];r[AB]=q[AB];
    if(!logw0<long double>(r,1.5L,w2)) undef++; else mref=std::max(mref,std::fabs((double)(w-w2)));
    bool pd; long double Dd=det4(q,pd),Q=0; for(int k=0;k<10;k++)Q=std::max(Q,q[k]); minChi=std::min(minChi,(double)(Dd/p4(Q)));
    for(int k=0;k<10;k++){ double x=q[k]/q[PQ]; lo[k]=std::min(lo[k],x); hi[k]=std::max(hi[k],x); minR=std::min(minR,(double)(q[k]/Q)); } }
  printf("点数 %ld，半域外 %ld，我的程序认为不允许或无定义 %ld，相邻重复 %ld\n",n,half,undef,dup);
  printf("|log w0(我) - log w0(作者)| 最大 %.2e；反射对称 A<->B,Q<->R 下最大差 %.2e；平均 log w0 %.4f\n",mx,mref,sum/n);
  printf("最小 det G/Q^4 = %.8f（门槛 0.0625）；最小 q_e/Q = %.4f\n",minChi,minR);
  const char*nm[10]={"PQ","PR","PA","PB","QR","QA","QB","RA","RB","AB"}; for(int k=0;k<10;k++) printf("  %s/PQ in [%.4f, %.4f]\n",nm[k],lo[k],hi[k]);
  if(n!=153006||half||undef||mx>1e-9||mref>1e-9) bad=1; printf(bad?"RESULT: FAILED\n":"RESULT: as stated\n"); return bad; }
