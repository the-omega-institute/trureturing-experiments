#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <cstdint>
#include <vector>
#include <cstdlib>
using namespace std;
int floor_div(int a,int n){int q=a/n,r=a%n;return q-(r<0);}
int ceil_div(int a,int n){return -floor_div(-a,n);}
bool witness(int a,int b,int n,int d){
 for(int u=-d;u<=d;++u)for(int v=-d;v<=d;++v){
  if(!u&&!v){if(n<=d)return true;continue;}
  int lo=min({0,u,v}),hi=max({0,u,v});
  if(hi-lo>d)continue;
  int q=a*u+b*v;
  if(ceil_div(hi-d-q,n)<=floor_div(lo+d-q,n))return true;
 }
 return false;
}
void witness_gap(int a,int b,int n,int k_expected,bool all_gap){
 // Exhaustive coordinates from strict barycentric inequalities.
 vector<array<int,3>> P;
 for(int t=1;t<n;++t){
  int r=(a*t+n-1)/n,s=(b*t+n-1)/n;
  if(n*(r+s)+(1-a-b)*t<n)P.push_back({r,s,t});
 }
 assert((int)P.size()==k_expected);
 assert(!witness(a,b,n,2)&&witness(a,b,n,3));
 int directions=0,gapped=0;
 for(int u=-3;u<=3;++u)for(int v=-3;v<=3;++v)for(int w=-3;w<=3;++w){
  if(!u&&!v&&!w)continue;
  int lo=min({0,u,v,a*u+b*v+n*w}),hi=max({0,u,v,a*u+b*v+n*w});
  if(hi-lo!=3)continue;
  ++directions;bool gap=false;
  for(int q=lo+1;q<hi;++q){
   bool hit=false;for(auto p:P)if(u*p[0]+v*p[1]+w*p[2]==q)hit=true;
   if(!hit)gap=true;
  }
  if(gap)++gapped;
  if(all_gap)assert(v==0 && w==0 && abs(u)==1 && gap);
 }
 assert(gapped>0);
 if(all_gap)assert(directions==2&&gapped==2);
 cout<<"witness "<<a<<","<<b<<","<<n<<" points="<<P.size()<<" directions="<<directions<<" gapped="<<gapped<<"\n";
 for(auto p:P)cout<<p[0]<<","<<p[1]<<","<<p[2]<<" ";cout<<"\n";
}
int main(){
 witness_gap(3,5,17,3,false); witness_gap(3,10,43,4,true);
 constexpr int K=9,N=85*K;
 array<uint64_t,K+1> counts{}, tested{}, mx{}, maxvol{};
 uint64_t clean=0,updates=0;
 for(int n=2;n<=N;++n){
  for(int a=1;a<n;++a)if(gcd(a,n)==1)
  for(int b=a;b<n;++b)if(gcd(b,n)==1&&gcd(a+b-1,n)==1){
   ++clean;
   int k=0,ra=0,rb=0;
   for(int t=1;t<n;++t){
    ra+=a; if(ra>=n)ra-=n;
    rb+=b; if(rb>=n)rb-=n;
    ++updates;
    if(ra+rb>n+t && ++k>K)break;
   }
   if(k==0||k>K)continue;
   assert(n<=85*k);
   ++counts[k];maxvol[k]=max(maxvol[k],(uint64_t)n);
   assert(witness(a,b,n,k+1)); ++tested[k];
   for(int d=1;d<=k+1;++d)if(witness(a,b,n,d)){mx[k]=max(mx[k],(uint64_t)d);break;}
  }
 }
 cout<<"clean="<<clean<<" update="<<updates<<"\n";
 for(int k=1;k<=K;++k)cout<<k<<" cases="<<counts[k]<<" verified="<<tested[k]<<" maxvolume="<<maxvol[k]<<" maxwidth="<<mx[k]<<"\n";
}
