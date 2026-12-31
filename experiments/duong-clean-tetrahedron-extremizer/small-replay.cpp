#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using I=long long;
I D(I a,I n){
    if(n==1) return 0;
    assert(a>0 && a<n);
    I numerator=n*n+a*a+1-3*a*n-n*D(n%a,a);
    assert(numerator%a==0);
    return numerator/a;
}
I invmod(I a,I n){
    I r=n,s=a,u=0,v=1;
    while(s){I q=r/s;I t=r-q*s;r=s;s=t;t=u-q*v;u=v;v=t;}
    assert(r==1);return (u%n+n)%n;
}
int main(){
 I scans=0, strong=0, equal=0, moduli=0, unitchecks=0;
 for(I n=20;n<5000;n++){
   std::vector<I> ds(n),inv(n),units,large;
   for(I a=1;a<n;a++) if(std::gcd(a,n)==1){
      units.push_back(a);ds[a]=D(a,n);inv[a]=invmod(a,n);++unitchecks;
      if(6*ds[a] < -n*n)large.push_back(a);
   }
   strong+=large.size();
   bool eq=false, expected=(n%12==8);
   for(I w2:large)for(I w3:units){
      I w4=(-1-w2-w3)%n; if(w4<0)w4+=n;
      if(!w4 || !inv[w4])continue;
      ++scans;
      if(w2==n-1||w3==n-1||w4==n-1||w2+w3==n||w2+w4==n||w3+w4==n)continue;
      I sum=ds[w2]+ds[w3]+ds[w4]+ds[(w3*inv[w2])%n]+ds[(w4*inv[w2])%n]+ds[(w4*inv[w3])%n];
      I num=2*n*n-6*n+4+sum;
      assert(num%(12*n)==0);
      I k=num/(12*n);assert(k>=0);
      if(k==0||n<12*k+8)continue;
      assert(n==12*k+8);
      eq=true; ++equal;
      std::array<I,4> w={1,w2,w3,w4};
      std::array<I,4> t={1,n-3,n/2+3,n/2-1};
      std::sort(t.begin(),t.end());
      bool same=false;
      for(I a:w){
         std::array<I,4> z;
         for(int i=0;i<4;i++)z[i]=(w[i]*inv[a])%n;
         std::sort(z.begin(),z.end());
         if(z==t)same=true;
      }
      assert(same);
   }
   assert(eq==expected);
   if(eq)++moduli;
 }
 std::cout<<"moduli 20..4999, unit Dedekind controls "<<unitchecks
   <<", strong pair candidates "<<strong<<", triple panels "<<scans
   <<", equality normalized panels "<<equal<<", equality moduli "<<moduli<<"\n";
 std::cout<<"PASS exact finite Duong bound and canonical equality\n";
}
