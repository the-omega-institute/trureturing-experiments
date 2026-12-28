#define main original_main
#include "check.cpp"
#undef main
#include <random>
bool has(I q,i128 v,i128 d){return i128(q.l)*d<=v*S&&v*S<=i128(q.r)*d;}
int main(){
 std::mt19937_64 g(292991); unsigned count=0;
 for(int z=0;z<100000;z++){
  i64 n=(i64)(g()%2001)-1000,m=1+g()%1000; i128 den=i128(n)*n+i128(m)*m,x=i128(m)*m-i128(n)*n,y=2*i128(n)*m;
  i128 d3=den*den*den,kr=4*x*x*x-3*x*den*den,ki=3*y*den*den-4*y*y*y;
  Cx k({fd(kr*S,d3),cd(kr*S,d3)},{fd(ki*S,d3),cd(ki*S,d3)});assert(clip(k));
  I xr=principalRootRe(k.r),ya=root(U-sq(xr));I half(-S/2,-S/2);I wi=root(I(3*S/4,3*S/4));Cx w(half,wi),w2(half,-wi);
  bool ok=false;for(int sg:{-1,1}){if(sg>0&&k.i.r<0)continue;if(sg<0&&k.i.l>0)continue;Cx h0(xr,sm(ya,sg));for(Cx h:{h0,h0*w,h0*w2})if(clip(h)&&has(h.r,x,den)&&has(h.i,y,den))ok=true;}
  assert(ok);count++;
 }
 for(i64 k:{-S,-S+1,-S/2,i64(0),S/2,S-1,S}){auto x=rootFloor(k);assert(cub(x)<=i128(k)*S*S);assert(x==S||cub(x+1)>i128(k)*S*S);}
 std::cout<<"PASS exact rational unit-circle cube inverse controls "<<count<<" and 7 endpoints\n";
}
