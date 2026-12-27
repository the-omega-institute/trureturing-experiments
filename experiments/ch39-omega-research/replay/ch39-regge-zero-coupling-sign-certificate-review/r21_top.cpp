// 独立核对 21：顶层阶段（top.cpp：hstop=.35，shrink 三轮）丢掉的部分是否真的不碰锥。
//   (a) 从根盒随机下降：每个结点对分、shrink(·,3)，被整盒丢掉的子盒与被切掉的条带交给我自己的判空程序；在留下的子盒里随机选一个继续。
//   (b) 正式清单里的盒：根盒的一条随机下降路径如果走到底，终点必须在清单里（坐标取整到 1e-7 后比对）。
//   ./r21 top35s.bin 路径数 种子 时限秒 [条带抽查率]
#include "auth/cert3/dfs.h"
#include <chrono>
#include <unordered_set>
#include <string>
extern "C" int mine_empty(const double*,const double*,int,double*,double*,double*);
static const int MAPA[10]={5,6,0,4,9,2,7,3,8,1};
// 判空：先用一次切平面上界；不够就把盒沿对数宽度最大的方向对分再判（我自己的细分），至多 nodes 个结点。返回 U<0 表示全部子盒都证明为空；L>0 表示找到锥内点。
static long NODES=0;
static void empt(const Box&B,double&U,double&L,int budget){ struct Q{ double lo[10],hi[10]; }; Q q; for(int k=0;k<10;k++){ q.lo[k]=B.lo[MAPA[k]]; q.hi[k]=B.hi[MAPA[k]]; } std::vector<Q> st(1,q); int n=0; L=-1e300; U=-1; while(!st.empty()){ q=st.back(); st.pop_back(); double u,l; n++; NODES++; mine_empty(q.lo,q.hi,120,&u,&l,0); L=mx(L,l); if(l>1e-9){ U=1; return; } if(u<0) continue; if(n+int(st.size())>budget){ U=u; return; } int k=0; double w=-1; for(int j=0;j<10;j++){ double x=std::log(q.hi[j]/q.lo[j]); if(x>w){ w=x; k=j; } } double m=std::sqrt(q.lo[k]*q.hi[k]); Q r=q; q.hi[k]=m; r.lo[k]=m; st.push_back(q); st.push_back(r); } }
struct Cnt{ long n=0,cert=0,hit=0,und=0; double wU=-1e300,wL=-1e300; void add(double U,double L){ n++; if(U<0) cert++; else if(L>1e-9) hit++; else { und++; wU=mx(wU,U); } wL=mx(wL,L); } void pr(const char*s){ printf("  %-26s %8ld 个：证明为空 %ld，未定 %ld（最大上界 %.2e），找到锥内点 %ld；已知点上最大 h %.2e\n",s,n,cert,und,wU,hit,wL); } };
static std::string key(const Box&B){ std::string s; for(int k=0;k<10;k++){ long a=std::lround(B.lo[k]*1e7),b=std::lround(B.hi[k]*1e7); s.append((char*)&a,8); s.append((char*)&b,8); } return s; }
int main(int argc,char**argv){ FILE*f=fopen(argv[1],"rb"); std::vector<Box> v; { fseek(f,0,SEEK_END); long n=ftell(f)/sizeof(Box); v.resize(n); fseek(f,0,SEEK_SET); if(fread(v.data(),sizeof(Box),n,f)!=size_t(n)) return 2; fclose(f); } std::unordered_set<size_t> S; std::hash<std::string> H; for(auto&B:v) S.insert(H(key(B))); long nb=v.size(); v.clear(); v.shrink_to_fit();
  long N=atol(argv[2]); Rng R(strtoull(argv[3],0,10)); double tm=atof(argv[4]); auto t0=std::chrono::steady_clock::now(); auto el=[&](){ return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); }; Cnt cd,cc; double PS=argc>5?atof(argv[5]):.03; long nodes=0,done=0,notin=0,both=0,round=0; long i=0; double U,L; std::unordered_set<size_t> seen;
  Box Rt=root(); { Box B=Rt; if(!shrink(B,3)) return 3; for(int k:E9) for(int sd=0;sd<2;sd++){ double cut=sd?Rt.hi[k]-B.hi[k]:B.lo[k]-Rt.lo[k]; if(cut>1e-9){ Box C=Rt; if(sd) C.lo[k]=B.hi[k]+1e-3*cut; else C.hi[k]=B.lo[k]-1e-3*cut; empt(C,U,L,2000000); cc.add(U,L); } } Rt=B; }
  for(;i<N&&el()<tm;i++){ Box B=Rt; for(;;){ if(width(B)<=.35){ done++; size_t h=H(key(B)); if(!S.count(h)){ bool ok=false; for(int s=0;s<4000&&!ok;s++){ std::string q; for(int k=0;k<10;k++){ long a=std::lround(B.lo[k]*1e7),b=std::lround(B.hi[k]*1e7); if(s){ a+=long(R.u()*3)-1; b+=long(R.u()*3)-1; } q.append((char*)&a,8); q.append((char*)&b,8); } ok=S.count(H(q)); } if(ok) round++; else notin++; } seen.insert(h); break; }
      Box a,b; int k=splitdim(B); halves(B,k,a,b); Box*ch[2]={&a,&b}; bool al[2]; for(int j=0;j<2;j++){ Box C=*ch[j]; nodes++; al[j]=shrink(*ch[j],3); if(!al[j]){ if(seen.insert(H(key(C))).second){ empt(C,U,L,200000); cd.add(U,L); } } else if(R.u()<PS) for(int e:E9) for(int sd=0;sd<2;sd++){ double cut=sd?C.hi[e]-ch[j]->hi[e]:ch[j]->lo[e]-C.lo[e]; if(cut>1e-6){ Box Z=C; if(sd) Z.lo[e]=ch[j]->hi[e]+1e-3*cut; else Z.hi[e]=ch[j]->lo[e]-1e-3*cut; empt(Z,U,L,200000); cc.add(U,L); } } }
      if(!al[0]&&!al[1]){ both++; break; } int j=al[0]&&al[1]?(R.u()<.5):(al[1]?1:0); B=*ch[j]; } }
  printf("清单 %ld 盒；随机路径 %ld 条，%.0f 秒，结点 %ld；到底 %ld（清单里逐位取整相同 %ld，末位取整后相同 %ld，不在清单 %ld），两个子盒都空 %ld\n",nb,i,el(),nodes,done,done-round-notin,round,notin,both); cd.pr("整盒丢掉（去重后全部）"); cc.pr("切掉的条带（抽查）"); printf("  我的判空程序共用结点 %ld\n",NODES);
  bool bad=cd.hit||cc.hit||notin; printf(bad?"RESULT: FAILED\n":"RESULT: as stated\n"); return bad; }
