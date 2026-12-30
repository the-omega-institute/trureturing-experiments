#include <array>
#include <vector>
#include <iostream>
#include <algorithm>
#include <map>
#include <cassert>
using namespace std;
using P=array<int,4>;
int det3(int a,int b,int c,int d,int e,int f,int g,int h,int i){return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);}
int det4(const array<P,4>&m){int v=0;for(int j=0;j<4;j++){int c[3],k=0;for(int z=0;z<4;z++)if(z!=j)c[k++]=z;v+=(j%2?-1:1)*m[0][j]*det3(m[1][c[0]],m[1][c[1]],m[1][c[2]],m[2][c[0]],m[2][c[1]],m[2][c[2]],m[3][c[0]],m[3][c[1]],m[3][c[2]]);}return v;}
P sub(P a,P b){for(int i=0;i<4;i++)a[i]-=b[i];return a;}
int main(){int d=2;vector<P> p;for(int a=0;a<=d;a++)for(int b=0;b<=d;b++)for(int c=0;c<=d;c++)for(int z=0;z<=d;z++)p.push_back({a,b,c,z});map<int,array<int,5>>found;map<int,long long>cand,pass;long long count=0;int n=p.size();
for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)for(int c=b+1;c<n;c++)for(int e=c+1;e<n;e++)for(int f=e+1;f<n;f++){
array<int,5> ix={a,b,c,e,f};array<P,4> m={sub(p[b],p[a]),sub(p[c],p[a]),sub(p[e],p[a]),sub(p[f],p[a])};int B=abs(det4(m));count++;if(B<=16||B>=24||B%2==0)continue;cand[B]++;bool ok=true;for(int omit=0;omit<5&&ok;omit++){int v[4],k=0;for(int z=0;z<5;z++)if(z!=omit)v[k++]=ix[z];array<P,3> q={sub(p[v[1]],p[v[0]]),sub(p[v[2]],p[v[0]]),sub(p[v[3]],p[v[0]])};for(int col=0;col<4;col++){int cols[3],j=0;for(int z=0;z<4;z++)if(z!=col)cols[j++]=z;int T=abs(det3(q[0][cols[0]],q[0][cols[1]],q[0][cols[2]],q[1][cols[0]],q[1][cols[1]],q[1][cols[2]],q[2][cols[0]],q[2][cols[1]],q[2][cols[2]]));if(2*T>B){ok=false;break;}}}if(ok){pass[B]++;if(!found.count(B))found[B]=ix;}
}
assert(count==25621596); assert(cand[17]==12288&&cand[19]==5952&&cand[21]==3264&&cand[23]==1152); assert(pass[17]==2304&&pass[19]==1920&&pass[21]==3264&&pass[23]==1152); cout<<"PASS panels="<<count<<"\n";for(int B:{17,19,21,23}){cout<<B<<" raw="<<cand[B]<<" admissible="<<pass[B];if(found.count(B))for(auto i:found[B]){cout<<" (";for(int k=0;k<4;k++)cout<<(k?",":"")<<p[i][k];cout<<")";}cout<<"\n";}}
