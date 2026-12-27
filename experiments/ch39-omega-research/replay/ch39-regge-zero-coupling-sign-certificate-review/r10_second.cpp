// 独立核对 10：引理 11、12 在正式剖分的随机叶子上。M_e = 8*sens_e/w_e^2 是程序用的二阶导数上界；与我自己的 -F_ee 差分比较。
//   ./r10 top35s.bin 顶层盒数 种子 时限 保留概率 每叶点数
#include "auth/cert3/dfs.h"
#include <chrono>
extern "C" double mine_mFee(const double*,int,double);
static const int MAPA[10]={5,6,0,4,9,2,7,3,8,1};
int main(int argc,char**argv){ FILE*f=fopen(argv[1],"rb"); fseek(f,0,SEEK_END); long nb=ftell(f)/sizeof(Box),N=atol(argv[2]); Rng R(strtoull(argv[3],0,10)); double tm=atof(argv[4]),keep=atof(argv[5]); int np=atoi(argv[6]); auto t0=std::chrono::steady_clock::now(); auto el=[&](){ return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); };
  double lam=1.5,nu=24,tau=450,hl=.25; int inv[10]; for(int k=0;k<10;k++) inv[MAPA[k]]=k; long nl=0,viol=0,cnt=0; double mr=-1e300,sr=0,mabs=0; std::vector<Box> st; long i=0; for(;i<N&&el()<tm;i++){ long id=long(R.u()*nb); Box T; fseek(f,id*sizeof(Box),SEEK_SET); if(fread(&T,sizeof T,1,f)!=1) return 2; st.assign(1,T); while(!st.empty()){ Box B=st.back(); st.pop_back(); if(!shrink(B,1)) continue; if(width(B)<=hl){ Leaf e; if(!leaf(B,lam,e)) continue; if(!e.fail&&nu*e.mass<=tau){ if(R.u()<keep){ nl++; for(int j=0;j<np;j++){ double x[10],q[10]; bool co=j<np/2; for(int k=0;k<10;k++) x[k]=B.lo[k]+(co?(R.u()<.5?0.:1.):R.u())*(B.hi[k]-B.lo[k]); x[5]=1; for(int k=0;k<10;k++) q[k]=x[MAPA[k]]; for(int ed:E9){ double M=8*e.sens[ed]/sq(e.w[ed]); double h=1e-4*x[ed],v=mine_mFee(q,inv[ed],h); cnt++; double r=v/M; mr=mx(mr,r); mabs=mx(mabs,-r); sr+=r; if(v>M*(1+1e-6)+1e-6) viol++; } } } continue; } } Box a,b; halves(B,splitdim(B),a,b); st.push_back(a); st.push_back(b); } }
  printf("叶子 %ld，比较 %ld 次：-F_ee/M_e 最大 %.4f，平均 %.4f，最负 %.3f；违例 %ld\n",nl,cnt,mr,sr/cnt,-mabs,viol); printf(viol?"RESULT: FAILED\n":"RESULT: as stated\n"); return viol>0; }
