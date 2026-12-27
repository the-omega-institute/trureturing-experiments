// 独立核对 8：随机抽一小部分顶层盒，原样走完作者的子树（作者的头文件、同样的编译选项、不投点），逐个核对被丢掉的部分。
//   ./r8 top35s.bin 盒数 我的种子 时限秒 [条带抽查率]
#include "auth/cert3/dfs.h"
#include <chrono>
extern "C" int mine_empty(const double*,const double*,int,double*,double*,double*);
static const int MAPA[10]={5,6,0,4,9,2,7,3,8,1};
static int empt(const Box&B,double&U,double&L,int it=3000){ double lo[10],hi[10]; for(int k=0;k<10;k++){ lo[k]=B.lo[MAPA[k]]; hi[k]=B.hi[MAPA[k]]; } return mine_empty(lo,hi,it,&U,&L,0); }
struct Cnt{ long n=0,cert=0,hit=0,und=0; double worstL=-1e300,worstU=-1e300; void add(double U,double L){ n++; if(U<0) cert++; else if(L>1e-9) hit++; else und++; worstL=mx(worstL,L); if(!(U<0)) worstU=mx(worstU,U); } void pr(const char*s){ printf("  %-34s %8ld 个：证明为空 %ld，未定 %ld（其中最大上界 %.2e），找到锥内点 %ld；已知点上最大 h %.2e\n",s,n,cert,und,worstU,hit,worstL); } };
int main(int argc,char**argv){ FILE*f=fopen(argv[1],"rb"); fseek(f,0,SEEK_END); long nb=ftell(f)/sizeof(Box),N=atol(argv[2]); Rng R(strtoull(argv[3],0,10)); double tm=atof(argv[4]),ps=argc>5?atof(argv[5]):.02; auto t0=std::chrono::steady_clock::now(); auto el=[&](){ return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); };
  double lam=1.5,nu=24,tau=450,hl=.25; Cnt cs,cl,cn,cc; long nodes=0,evals=0,leaves=0,fail[8]={0},big=0,deep=0,nanall=0,nandrop=0,nanleaf=0,winbad=0,winn=0,nanmass=0; double mass=0,mass2=0,gapw=1e300; long i=0; std::vector<Box> st;
  for(;i<N&&el()<tm;i++){ long id=long(R.u()*nb); Box T; fseek(f,id*sizeof(Box),SEEK_SET); if(fread(&T,sizeof T,1,f)!=1) return 2; st.assign(1,T); double mb=0; while(!st.empty()){ Box B=st.back(),B0=B; st.pop_back(); nodes++; double U,L; if(!shrink(B,1)){ if(R.u()<ps*4){ empt(B0,U,L); cs.add(U,L); } continue; }
      if(R.u()<ps) for(int k:E9) for(int sd=0;sd<2;sd++){ double cut=sd?B0.hi[k]-B.hi[k]:B.lo[k]-B0.lo[k]; if(cut>1e-6){ Box S=B0; if(sd) S.lo[k]=B.hi[k]+1e-3*cut; else S.hi[k]=B.lo[k]-1e-3*cut; empt(S,U,L,1000); cc.add(U,L); } }
      double w=width(B); if(w<=hl){ Leaf e; evals++; // 中心三角形与窗口
        bool nr=false; { Fr fr; double c[10]; for(int k=0;k<10;k++) c[k]=.5*(B.lo[k]+B.hi[k]); if(frame(c[5],c[6],c[9],fr)){ Ax a=axA(fr,c[0],c[3]),b=axB(fr,c[4],c[7]); nr=!(a.rho2>1e-12&&b.rho2>1e-12); } else nr=true; } nanall+=nr;
        if(!leaf(B,lam,e)){ nandrop+=nr; empt(B,U,L); (nr?cn:cl).add(U,L); continue; }
        if(!(e.mass>=0)) nanmass++; if(!e.fail&&nu*e.mass<=tau){ leaves++; nanleaf+=nr; mass+=e.mass; mb+=e.mass; continue; } if(e.fail) fail[e.fail]++; else big++; if(w<1e-3) deep++; }
      Box a,b; halves(B,splitdim(B),a,b); st.push_back(a); st.push_back(b); } mass2+=mb*mb; }
  double mu=mass/i,se=std::sqrt(mass2/i-mu*mu)/std::sqrt(double(i)); printf("顶层盒 %ld 个（共 %ld），%.0f 秒；节点 %ld，leaf 调用 %ld，叶子 %ld；leaf 失败再分：",i,nb,el(),nodes,evals,leaves); for(int k=1;k<8;k++) printf(" %d:%ld",k,fail[k]); printf("，质量过大 %ld，过深 %ld，质量为 NaN %ld\n",big,deep,nanmass);
  printf("  外推总质量 %.4e +- %.1e，外推叶子数 %.4e\n",mu*nb,se*nb,double(leaves)/i*nb); cs.pr("shrink 整盒丢掉（抽查）"); cc.pr("shrink 切掉的条带（抽查）"); cl.pr("leaf 返回 false（全部）"); cn.pr("其中中心三角形退化"); printf("  中心三角形退化：全部 leaf 调用 %ld 次，返回 false %ld，成为叶子 %ld\n",nanall,nandrop,nanleaf); (void)winbad;(void)winn;(void)gapw;
  bool bad=cs.hit||cl.hit||cn.hit||cc.hit||nanleaf||nanmass||deep; printf(bad?"RESULT: FAILED\n":"RESULT: as stated\n"); return bad; }
