#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <numeric>
#include <set>
#include <tuple>
#include <vector>
using I=int64_t;using V=std::vector<int>;using R=std::vector<I>;using Mat=std::vector<R>;using Edge=std::array<int,3>;using Cell=std::array<int,2>;using W=std::array<V,3>;
struct Counts{I graph=0,color=0,fractional=0,collision=0,integral=0,hole=0;void add(const Counts&b){graph+=b.graph;color+=b.color;fractional+=b.fractional;collision+=b.collision;integral+=b.integral;hole+=b.hole;}};
I bound=0;
void guard(I x){bound=std::max(bound,x<0?-x:x);assert(x>=-100000000&&x<=100000000);}
std::vector<V> wp(const V&w){V p(w.size());std::iota(p.begin(),p.end(),0);std::vector<V> out;do{bool ok=true;for(int i=0;i<(int)w.size();i++)if(w[i]!=w[p[i]])ok=false;if(ok)out.push_back(p);}while(std::next_permutation(p.begin(),p.end()));return out;}
// Bareiss exact independent-column solve. Return true iff the support matrix
// columns are independent and the unique solution has every weight in (0,1).
bool fractional(const std::vector<Edge>&E,const W&w){
 int r=w[0].size(),c=w[1].size(),s=w[2].size(),n=r+c+s,m=E.size();
 Mat A(n,R(m+1));for(int j=0;j<m;j++){A[E[j][0]][j]=1;A[r+E[j][1]][j]=1;A[r+c+E[j][2]][j]=1;}
 for(int i=0;i<r;i++)A[i][m]=w[0][i];for(int j=0;j<c;j++)A[r+j][m]=w[1][j];for(int k=0;k<s;k++)A[r+c+k][m]=w[2][k];
 I prev=1;
 for(int j=0;j<m;j++){
  int p=j;while(p<n&&!A[p][j])p++;if(p==n)return false;std::swap(A[p],A[j]);
  I pivot=A[j][j];
  for(int i=j+1;i<n;i++){
   for(int k=j+1;k<=m;k++){I z=A[i][k]*pivot-A[i][j]*A[j][k];assert(z%prev==0);A[i][k]=z/prev;guard(A[i][k]);}
   A[i][j]=0;
  }
  prev=pivot;
 }
 for(int i=m;i<n;i++)if(A[i][m])return false;
 I den=std::abs(prev);R num(m);
 for(int j=m-1;j>=0;j--){I z=den*A[j][m];for(int k=j+1;k<m;k++)z-=A[j][k]*num[k];assert(z%A[j][j]==0);num[j]=z/A[j][j];if(num[j]<=0||num[j]>=den)return false;}
 for(int t=0;t<3;t++)for(int i=0;i<(int)w[t].size();i++){I z=0;for(int j=0;j<m;j++)if(E[j][t]==i)z+=num[j];assert(z==den*w[t][i]);}
 return true;
}
// Integer row-lattice echelon by unimodular Euclidean elimination.
struct Lattice{Mat a;V piv;int n;
 Lattice(Mat A,int N):a(std::move(A)),n(N){
  int r=0,M=a.size();
  for(int j=0;j<n;j++){
   int p=r;while(p<M&&!a[p][j])p++;if(p==M)continue;std::swap(a[r],a[p]);
   for(int i=r+1;i<M;i++)while(a[i][j]){
    I q=a[r][j]/a[i][j];
    for(int k=j;k<n;k++){a[r][k]-=q*a[i][k];guard(a[r][k]);}
    std::swap(a[r],a[i]);
   }
   if(a[r][j]<0)for(auto&x:a[r])x=-x;
   piv.push_back(j);r++;
  }
  a.resize(r);
 }
 bool oddzero(R v)const{
  for(int row=0;row<(int)a.size();row++){
   int j=piv[row];I d=a[row][j],g=std::gcd(v[j],d),den=d/g,num=v[j]/g;
   if(den&(den-1))return false; // required coefficient has odd denominator.
   for(int k=0;k<n;k++){v[k]=den*v[k]-num*a[row][k];guard(v[k]);}
  }
  return std::all_of(v.begin(),v.end(),[](I z){return !z;});
 }
};
int classify(const std::vector<Edge>&E,const W&w){
 int r=w[0].size(),c=w[1].size(),s=w[2].size(),n=r+c+s-2;
 auto gen=[&](int t,int i){R v(n);if(t==0&&i)v[i-1]=1;if(t==1&&i)v[r+i-2]=1;if(t==2)v[r+c+i-2]=1;return v;};
 auto eq=[&](int i,int j,int k){R v=gen(0,i),b=gen(1,j),d=gen(2,k);for(int l=0;l<n;l++)v[l]+=b[l]-d[l];return v;};
 Mat rows;for(auto e:E)rows.push_back(eq(e[0],e[1],e[2]));R moment(n);
 for(int t=0;t<3;t++)for(int i=0;i<(int)w[t].size();i++){R v=gen(t,i);for(int j=0;j<n;j++)moment[j]+=I(t==2?-1:1)*I(w[t][i])*v[j];}
 rows.push_back(moment);Lattice L(rows,n);
 for(int t=0;t<3;t++)for(int i=0;i<(int)w[t].size();i++)for(int j=0;j<i;j++){
  R v=gen(t,i),q=gen(t,j);for(int l=0;l<n;l++)v[l]-=q[l];if(L.oddzero(v))return 0;
 }
 std::vector<V> lookup(r,V(c,-1));
 for(int i=0;i<r;i++)for(int j=0;j<c;j++)for(int k=0;k<s;k++)if(L.oddzero(eq(i,j,k))){assert(lookup[i][j]==-1);lookup[i][j]=k;}
 V X,Y;for(int i=0;i<r;i++)for(int j=0;j<w[0][i];j++)X.push_back(i);for(int i=0;i<c;i++)for(int j=0;j<w[1][i];j++)Y.push_back(i);
 do{V Z(s);bool ok=true;for(int i=0;i<(int)X.size();i++){int z=lookup[X[i]][Y[i]];if(z<0||++Z[z]>w[2][z]){ok=false;break;}}if(ok&&Z==w[2])return 1;}while(std::next_permutation(Y.begin(),Y.end()));
 return 2; // survives the two obstruction tests.
}
void colors(const std::vector<Cell>&edges,const W&w,Counts&out){
 int r=w[0].size(),c=w[1].size(),s=w[2].size(),m=edges.size();
 V used_r(r),used_c(c),count(s);std::vector<Edge>E;
 auto rec=[&](auto&&self,int i)->void{
  int need=0;for(int j=0;j<s;j++)need+=std::max(0,w[2][j]+1-count[j]);if(need>m-i)return;
  if(i==m){
   out.color++;if(!fractional(E,w))return;out.fractional++;
   int k=classify(E,w);if(k==0)out.collision++;else if(k==1)out.integral++;else{out.hole++;std::cerr<<"SURVIVOR ";for(auto e:E)std::cerr<<e[0]<<e[1]<<e[2]<<" ";std::cerr<<"\n";}
   return;
  }
  int x=edges[i][0],y=edges[i][1];
  for(int k=0;k<s;k++){
   if((used_r[x]|used_c[y])&(1<<k))continue;
   if(!count[k]){bool unused=false;for(int l=0;l<k;l++)if(w[2][l]==w[2][k]&&!count[l])unused=true;if(unused)continue;}
   used_r[x]|=1<<k;used_c[y]|=1<<k;count[k]++;E.push_back({x,y,k});self(self,i+1);E.pop_back();count[k]--;used_r[x]^=1<<k;used_c[y]^=1<<k;
  }
 };
 rec(rec,0);
}
Counts run(const W&w,int degree){
 int r=w[0].size(),c=w[1].size(),s=w[2].size(),lo=degree+std::max({r,c,s}),hi=r+c+s-2;
 auto P=wp(w[0]),Q=wp(w[1]);std::vector<uint8_t>seen(1u<<(r*c));Counts result;V cols(c);
 // Enumerate row masks lexicographically, with required degrees and support budget.
 auto rec=[&](auto&&self,int i,uint32_t mask,int m)->void{
  if(i==r){
   if(m<lo||m>hi)return;for(int j=0;j<c;j++)if(cols[j]<=w[1][j])return;
   if(seen[mask])return;
   std::vector<Cell>E;for(int x=0;x<r;x++)for(int y=0;y<c;y++)if(mask&(1u<<(x*c+y)))E.push_back({x,y});
   // Mark entire orbit under weighted row and column permutations.
   for(auto&p:P)for(auto&q:Q){uint32_t z=0;for(auto e:E)z|=1u<<(p[e[0]]*c+q[e[1]]);seen[z]=1;}
   result.graph++;colors(E,w,result);return;
  }
  for(uint32_t z=1;z<(1u<<c);z++){
   int t=__builtin_popcount(z);if(t<=w[0][i]||m+t>hi)continue;
   bool ok=true;for(int j=0;j<c;j++){cols[j]+=(z>>j)&1;if(cols[j]+r-i-1<=w[1][j])ok=false;}
   if(ok)self(self,i+1,mask|(z<<(i*c)),m+t);
   for(int j=0;j<c;j++)cols[j]-=(z>>j)&1;
  }
 };
 rec(rec,0,0,0);return result;
}
void print(const Counts&a){std::cout<<a.graph<<" "<<a.color<<" "<<a.fractional<<" "<<a.collision<<" "<<a.integral<<" "<<a.hole;}
int main(int argc,char**argv){
 int k=argc>1?std::atoi(argv[1]):4;assert(k==3||k==4||k==5);
 std::vector<V> types=k==3?std::vector<V>{{1,1,1}}:k==4?std::vector<V>{{2,1,1},{1,1,1,1}}:std::vector<V>{{3,1,1},{2,2,1},{2,1,1,1},{1,1,1,1,1}};
 Counts total;
 for(int i=0;i<(int)types.size();i++)for(int j=i;j<(int)types.size();j++)for(int l=j;l<(int)types.size();l++){
  W w={types[i],types[j],types[l]};Counts a=run(w,k);total.add(a);
  std::cout<<"type "<<i<<j<<l<<" ";print(a);std::cout<<std::endl;
 }
 std::cout<<"TOTAL "<<k<<" ";print(total);std::cout<<" max checked integer "<<bound<<std::endl;assert(!total.hole);
}
