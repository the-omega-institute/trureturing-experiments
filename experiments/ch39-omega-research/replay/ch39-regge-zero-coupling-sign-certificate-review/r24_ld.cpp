// 独立核对 24（乙）：同样的输入用扩展精度（六十四位尾数，不开快速数学）重算，并且去掉作者加的全部外向余量。
// 要看的是：双精度带余量的结果是否总在“精确值”的安全一侧。
//   ./r24_ld 前缀
#include "r24/ld/cert3/leaf.h"
#include <cstdio>
int main(int argc,char**argv){ std::string p=argv[1]; double r[52]; bool bad=false;
  { FILE*f=fopen((p+"_tight.f64").c_str(),"rb"); long n=0,both0=0,d0=0,l0=0,un=0,in=0; real worst=1e9,maxd=0; while(fread(r,8,52,f)==52){ n++; Box B; real m[10]; for(int k=0;k<10;k++){ B.lo[k]=r[k]; B.hi[k]=r[10+k]; m[k]=r[20+k]; } int x=tight(B,m),y=int(r[30]); if(y==0){ if(x==0) both0++; else d0++; continue; } if(y<0||x<0){ if(y!=x) un++; continue; } if(x==0){ l0++; continue; } in++; for(int k=0;k<10;k++) if(k!=5){ real a=B.lo[k]-r[31+k],b=r[41+k]-B.hi[k]; worst=std::min(worst,std::min(a,b)); maxd=std::max(maxd,std::max(a,b)); } } fclose(f);
    printf("tight：%ld 次。双精度判空 %ld 次，扩展精度也判空 %ld 次、不判空 %ld 次；只有扩展精度（无余量）判空 %ld 次；可实现性判断不同 %ld 次\n",n,both0+d0,both0,d0,l0,un);
    printf("   两边都给出盒的 %ld 次：双精度盒在每条边上都包住扩展精度盒，最小富余 %.3Le，最大富余 %.3Le\n",in,worst,maxd); if(d0||worst<0) bad=true; }
  { FILE*f=fopen((p+"_leaf.f64").c_str(),"rb"); long n=0,e0=0,e1=0,fd=0,md=0,nl=0,nn=0,ni=0,ib=0,na=0; real wa=1e9,wN=1e9,ws=1e9,wp=1e9,dM=0,da=0; real lam=1.5L; while(fread(r,8,52,f)==52){ n++; Box B; for(int k=0;k<10;k++){ B.lo[k]=r[k]; B.hi[k]=r[10+k]; } Leaf e; e.a=e.sp=e.lN=e.phi=e.m=0; e.mode=0; bool ok=leaf(B,lam,e); if(!r[20]){ if(!ok) e0++; else e1++; continue; } if(!ok){ nn++; continue; } if(e.fail!=int(r[21])){ fd++; continue; } if(e.fail) continue; 
      // 用双精度给出的参数，在扩展精度里重算总质量
      real sd=0,s8=0,s9=0,lw=0; int mode=int(r[22]); for(int k=0;k<9;k++){ int ed=E9[k]; real g=r[29+ed],w=B.hi[ed]-B.lo[ed]; if(k<8){ s8+=g*w*g*w; lw+=std::log(w); } else s9=g*w*g*w; } sd=(real)r[24]+24*lam*lam*(s8+(mode?s9:0)); real b=24*lam*(real)r[23]/std::sqrt((real)r[24]),m=(b+std::sqrt(b*b+112))/4,gm=14*std::log(m)-m*m+b*m,lM=(real)r[25]+std::log((real)r[26])+lw-7.5L*std::log((real)r[24])+.5L*std::log(PI)+gm; if(std::isfinite(r[27])) dM=std::max(dM,std::fabs((real)r[27]/std::exp(lM)-1)); else { ni++; if(r[39]!=0||lM<700) ib++; } if(r[39]!=0) na++; 
      if(e.mode!=mode){ md++; continue; } nl++; real s2=0; for(int k=0;k<9;k++) if(k<8||e.mode){ real g=e.g[E9[k]],w=B.hi[E9[k]]-B.lo[E9[k]]; s2+=g*w*g*w; } real sl=e.sp+24*lam*lam*s2; 
      // 两边的梯度可能差末位，a 相对各自的梯度；把梯度差按盒半宽折进 a
      real dg=0; for(int k=0;k<9;k++) if(k<8||e.mode) dg+=std::fabs(e.g[E9[k]]-(real)r[29+E9[k]])*(B.hi[E9[k]]-B.lo[E9[k]])/2; wa=std::min(wa,(real)r[23]-e.a-dg); da=std::max(da,dg); wN=std::min(wN,(real)r[25]-e.lN); ws=std::min(ws,1-sd/sl); if(mode) wp=std::min(wp,(real)r[26]/e.phi-1); } fclose(f);
    printf("leaf：%ld 次。双精度判空 %ld 次，扩展精度也判空 %ld 次、不判空 %ld 次；只有扩展精度（无余量）判空 %ld 次；失败代码不同 %ld 次；选的包络种类不同 %ld 次\n",n,e0+e1,e0,e1,nn,fd,md);
    printf("   同种包络 %ld 次：a 的最小富余 %.3Le（已扣去梯度末位差，至多 %.1Le），log N 的最小富余 %.3Le，sigma 的最小相对富余 %.3Le，phi 的最小相对富余 %.3Le\n",nl,wa,da,wN,ws,wp); printf("   总质量：双精度与扩展精度（同样参数）的最大相对差 %.2Le；其中被收为叶子的 %ld 个；质量溢出成无穷 %ld 个，被误收为叶子或本不该溢出的 %ld 个\n",dM,na,ni,ib); if(e1||wa<0||wN<0||ws<-1e-15L||wp<0||dM>1e-11L||ib) bad=true; }
  puts(bad?"RESULT: FAILED":"RESULT: as stated"); return bad; }
