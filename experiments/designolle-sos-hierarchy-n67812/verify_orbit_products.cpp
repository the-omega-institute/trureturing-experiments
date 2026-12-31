// Independent exact integer marginal product oracle. Unlike the generation
// transform, this checks every ORDERED Gram pair, reduces the entire word,
// and does not identify reversals. Accumulation uses signed 128-bit integers.
#include <iostream>
#include <vector>
#include <array>
#include <unordered_map>
#include <string>
#include <algorithm>
#include <cstdint>
using namespace std;
struct Word {int len; array<int,4> a;};
int n;
int setting(int x){if(x==0)return 0;return x<n?1:2;}
uint64_t orbit_of_product(const Word& u,const Word& v){
 int reduced[8],length=0;
 for(int k=0;k<u.len+v.len;k++){
  int a=k<u.len?u.a[u.len-1-k]:v.a[k-u.len];
  if(length>0&&setting(reduced[length-1])==setting(a)){
   if(reduced[length-1]!=a)return 0;
  }else reduced[length++]=a;
 }
 // canonical labels are group*10+first-occurrence index, then packed base32
 int seen[64];fill(seen,seen+64,-1);int next[3]={0,0,0};uint64_t key=1;
 for(int j=0;j<length;j++){
  int a=reduced[j],g=setting(a);
  if(seen[a]<0)seen[a]=g*10+next[g]++;
  key=(key<<5)|seen[a];
 }
 return key;
}
string decimal128(__int128 x){if(!x)return "0";bool neg=x<0; if(neg)x=-x;string s;while(x){s.push_back('0'+int(x%10));x/=10;}if(neg)s.push_back('-');reverse(s.begin(),s.end());return s;}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 int m;cin>>n>>m;if(n<5||n>16)return 1;
 vector<Word>words(m);for(Word&w:words){cin>>w.len;if(w.len<0||w.len>4)return 2;for(int j=0;j<w.len;j++){cin>>w.a[j];if(w.a[j]<0||w.a[j]>=2*n-1)return 3;}}
 int sec;cin>>sec;uint64_t pairs=0;
 for(int k=0;k<sec;k++){
  int d,b;cin>>d>>b;if(d<=0||b<=0)return 4;
  vector<vector<pair<int,int64_t>>>B(b);
  for(auto&col:B){int l;cin>>l;if(l<0||l>m)return 5;col.resize(l);for(auto&x:col){cin>>x.first>>x.second;if(x.first<0||x.first>=m||x.second<-1000000000LL||x.second>1000000000LL)return 6;}}
  for(int i=0;i<b;i++)for(int j=0;j<b;j++){
   unordered_map<uint64_t,__int128> coeff;coeff.reserve(256);
   for(const auto& a:B[i])for(const auto& b0:B[j]){
    uint64_t key=orbit_of_product(words[a.first],words[b0.first]);
    if(key){coeff[key]+=(__int128)a.second*b0.second;pairs++;}
   }
   for(auto z:coeff)if(z.second)
    cout<<k<<' '<<i<<' '<<j<<' '<<z.first<<' '<<decimal128(z.second*d)<<'\n';
  }
  cerr<<"ordered oracle sector "<<k<<" pair products "<<pairs<<"\n";
 }
 cout<<"COUNT "<<pairs<<"\n";
}
