#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
static inline int st(int l){return (l-1)>>2;}
static inline int ax(int l){return ((l-1)&3)+1;}
static inline int let(int s,int a){return s*4+a;}
const int inv5[5]={0,1,3,2,4};
struct Word{uint8_t a[6];int len;};
static inline U canonical(const Word& w,const Word& z){
 int a[12]; int n=0;
 auto add=[&](int l){
  if(n&&st(a[n-1])==st(l)){
   int v=(ax(a[n-1])+ax(l))%5,s=st(l);n--;if(v)a[n++]=let(s,v);
  }else a[n++]=l;
 };
 for(int i=w.len-1;i>=0;i--)add(let(st(w.a[i]),5-ax(w.a[i])));
 for(int i=0;i<z.len;i++)add(z.a[i]);
 // cyclic reduction; only if first/last same setting
 int first=0,last=n;
 while(last-first>1 && st(a[first])==st(a[last-1])){
  int s=st(a[first]),v=(ax(a[first])+ax(a[last-1]))%5;
  last--;
  if(v)a[first]=let(s,v);else first++;
 }
 n=last-first;if(!n)return 1;
 U best=~U(0);
 for(int rev=0;rev<2;rev++)for(int k=0;k<n;k++){
  int sd[4]={-1,-1,-1,-1},ad[4]={0,0,0,0},cnt=0;
  U q=1;
  for(int j=0;j<n;j++){
   int idx=rev?(k-j+n)%n:(k+j)%n;
   int l=a[first+idx],s=st(l),x=ax(l);
   if(sd[s]<0){sd[s]=cnt++;ad[s]=inv5[x];}
   q=(q<<5)|let(sd[s],x*ad[s]%5);
  }
  if(q<best)best=q;
 }
 return best;
}

int main(int argc,char**argv){
 if(argc!=4)return 2;
 ifstream in(argv[1]);int n;in>>n;vector<Word> W(n);
 for(auto &a:W){in>>a.len;for(int j=0;j<a.len;j++){int q;in>>q;a.a[j]=q;}}
 int ns;in>>ns;
 vector<U> keys;unordered_map<U,uint32_t> ids;ids.reserve(500000);
 for(int si=0;si<ns;si++){
  int L,den;in>>L>>den;
  vector<int> basis(L);vector<vector<array<int,3>>> polys(L);
  for(int j=0;j<L;j++){
   int k;in>>basis[j]>>k;
   polys[j].resize(k);int64_t mass=0;for(auto &z:polys[j]){in>>z[0]>>z[1]>>z[2];assert(0<=z[0]&&z[0]<n);mass+=abs((int64_t)z[1])+abs((int64_t)z[2]);}assert(mass<=2304);
  }
  vector<uint64_t> ptr;ptr.reserve((size_t)L*(L+1)/2+1);ptr.push_back(0);
  vector<uint32_t> ii;vector<int32_t> rr,im;
  vector<pair<uint32_t,pair<int,int>>> tmp;
  for(int i=0;i<L;i++){
   for(int j=0;j<=i;j++){
    tmp.clear();tmp.reserve(polys[j].size());
    for(auto z:polys[j]){
     U q=canonical(W[basis[i]],W[z[0]]);uint32_t k;
     auto it=ids.find(q);
     if(it==ids.end()){k=keys.size();keys.push_back(q);ids.emplace(q,k);}else k=it->second;
     tmp.push_back({k,{z[1],z[2]}});
    }
    sort(tmp.begin(),tmp.end(),[](auto&a,auto&b){return a.first<b.first;});
    for(size_t k=0;k<tmp.size();){
     uint32_t id=tmp[k].first;int a=0,b=0;
     do{a+=tmp[k].second.first;b+=tmp[k].second.second;k++;}while(k<tmp.size()&&tmp[k].first==id);
     if(a||b){ii.push_back(id);rr.push_back(a);im.push_back(b);}
    }
    ptr.push_back(ii.size());
   }
  }
  string fn=string(argv[2])+to_string(si);
  ofstream f(fn+".ptr",ios::binary);f.write((char*)ptr.data(),ptr.size()*8);
  ofstream g(fn+".idx",ios::binary);g.write((char*)ii.data(),ii.size()*4);
  ofstream h(fn+".r",ios::binary);h.write((char*)rr.data(),rr.size()*4);
  ofstream k(fn+".i",ios::binary);k.write((char*)im.data(),im.size()*4);
  ofstream md(fn+".meta");md<<L<<" "<<den<<" "<<ii.size()<<"\n";
  cerr<<"sector "<<si<<" size "<<L<<" nnz "<<ii.size()<<" keys "<<keys.size()<<"\n";
 }
 ofstream ko(argv[3]);for(auto x:keys)ko<<x<<"\n";
 cerr<<"DONE sectors "<<ns<<" keys "<<keys.size()<<"\n";
}
