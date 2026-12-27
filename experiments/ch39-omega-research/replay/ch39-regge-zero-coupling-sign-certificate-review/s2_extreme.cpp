// 极端点生成器：允许锥（对数坐标、尺度固定为 sum=0）里，每个行走者带一个随机线性倾斜 exp(beta c.x)，随机游走 Metropolis。
//   ./s2 nwalk steps beta seed out     每个行走者只记最后一点
#include "reader.h"
#include <cstring>
using namespace reader;
int main(int c,char**v){ long W=atol(v[1]),T=atol(v[2]); double beta=atof(v[3]); Rng g(strtoull(v[4],0,10)); FILE*o=fopen(v[5],"wb"); double lo[10],hi[10]; for(int k=0;k<10;k++){lo[k]=1e9;hi[k]=-1e9;}
  auto in=[&](const double*x){ double q[10]; for(int k=0;k<10;k++) q[k]=std::exp(x[k]); bool pd; double D=det4(q,pd); if(!pd) return false; double Q=0; for(double y:q) Q=std::max(Q,y); return 16*D>=p4(Q); };
  for(long i=0;i<W;i++){ double x[10]={0},cc[10],s=0; int kind=i%3; for(int k=0;k<10;k++) cc[k]=0; if(kind==0){ cc[int(g.u()*10)]=g.u()<.5?1:-1; } else if(kind==1){ for(int k=0;k<10;k++) cc[k]=g.n(); } else { int a=int(g.u()*10),b=int(g.u()*10); cc[a]+=1; cc[b]-=1; } double m=0; for(double y:cc) m+=y/10; for(double&y:cc){ y-=m; s+=y*y; } s=std::sqrt(s); if(!(s>1e-9)) continue; for(double&y:cc) y/=s; double st=.2; for(long t=0;t<T;t++){ double y[10],me=0,dl=0; for(int k=0;k<10;k++){ y[k]=x[k]+st*g.n(); me+=y[k]/10; } for(int k=0;k<10;k++){ y[k]-=me; dl+=cc[k]*(y[k]-x[k]); } bool ok=in(y)&&std::log(g.u())<beta*dl; if(ok) std::memcpy(x,y,80); st*=std::exp((ok?.77:-.23)*3./std::pow(t+10.,.6)); } double q[10]; for(int k=0;k<10;k++) q[k]=std::exp(x[k]); fwrite(q,8,10,o); for(int k=0;k<10;k++){ double r=q[k]/q[PQ]; lo[k]=std::min(lo[k],r); hi[k]=std::max(hi[k],r); } }
  fclose(o); printf("极端点 %ld 个；q_e/q_PQ 的范围：",W); for(int k=0;k<10;k++) printf(" [%.3f,%.3f]",lo[k],hi[k]); printf("\n"); }
