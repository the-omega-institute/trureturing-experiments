#include <bits/stdc++.h>
using namespace std;using U=uint64_t;
int P[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}},M[3][2]={{0,5},{1,4},{2,3}},tri[3]={11,21,38},opp[6]={5,4,3,2,1,0};
struct B{int sy;U mask;}; vector<B> ch[9],lefts[512];
int bit(int i,int j){return 6*i+j;}
int vm[6];
bool forest(int mask){
 if(__builtin_popcount((unsigned)mask)>3)return false;
 if(__builtin_popcount((unsigned)mask)<3)return true;
 int d[4]={};for(int k=0;k<6;k++)if(mask>>k&1)d[P[k][0]]++,d[P[k][1]]++;
 sort(d,d+4);return d[0]==1&&d[1]==1&&d[2]==2&&d[3]==2; // P4 only: triangles/stars already excluded
}
unordered_set<U> valid;
int64_t countall=0,countnear=0,countforced=0;
void test(U x){
 countall++;
 int R[6]={},C[6]={},nr[6]={},nc[6]={},mustR=0,mustC=0;
 for(int i=0;i<6;i++)for(int j=0;j<6;j++)if(x>>bit(i,j)&1){R[i]|=vm[j];C[j]|=vm[i];nr[i]++;nc[j]++;}
 for(int i=0;i<6;i++)if(nr[i]<2||nc[i]<2)return;
 for(int a=0;a<4;a++)for(int b=0;b<4;b++){
   int nr=0,nc=0;
   for(int i=0;i<6;i++)if((vm[i]>>a&1)&&(R[i]>>b&1))nr++;
   for(int j=0;j<6;j++)if((vm[j]>>b&1)&&(C[j]>>a&1))nc++;
   if(nr<2||nc<2)return;
 }
 countnear++;
 for(int i=0;i<6;i++){
   if(R[i]&~R[opp[i]])mustR|=1<<i;
   if(C[i]&~C[opp[i]])mustC|=1<<i;
 }
 for(int A=0;A<3;A++)for(int B=0;B<3;B++){
   int m=0;for(int a=0;a<2;a++)for(int b=0;b<2;b++)if(x>>bit(M[A][a],M[B][b])&1)m|=1<<(2*a+b);
   if(m==3)mustR|=1<<M[A][0];if(m==12)mustR|=1<<M[A][1];
   if(m==5)mustC|=1<<M[B][0];if(m==10)mustC|=1<<M[B][1];
 }
 if(!forest(mustR)||!forest(mustC))return;
 countforced++;valid.insert(x);
}
void first(int k,int s,U x){if(k==4){lefts[s].push_back({0,x});return;}for(auto q:ch[k])first(k+1,s^q.sy,x|q.mask);}
void last(int k,int s,U x){if(k==9){for(auto q:lefts[s])test(x|q.mask);return;}for(auto q:ch[k])last(k+1,s^q.sy,x|q.mask);}
int main(){
 for(int i=0;i<6;i++)vm[i]=(1<<P[i][0])|(1<<P[i][1]);
 for(int A=0;A<3;A++)for(int B=0;B<3;B++)for(int m=0;m<16;m++)if(__builtin_popcount((unsigned)m)!=1){
  int s=0;U x=0;for(int a=0;a<2;a++)for(int b=0;b<2;b++)if(m>>(2*a+b)&1){
    int i=M[A][a],j=M[B][b];x|=1ULL<<bit(i,j);
    for(int t=0;t<3;t++)for(int u=0;u<3;u++)if((tri[t]>>i&1)&&(tri[u]>>j&1))s^=1<<(3*t+u);
  }
  ch[3*A+B].push_back({s,x});
 }
 first(0,0,0);last(4,0,0);cerr<<countall<<" "<<countnear<<" "<<countforced<<"\n";
 vector<array<int,6>> perms;array<int,4> p={0,1,2,3};do{
   array<int,6> q;for(int i=0;i<6;i++){int a=p[P[i][0]],b=p[P[i][1]];if(a>b)swap(a,b);for(int j=0;j<6;j++)if(P[j][0]==a&&P[j][1]==b)q[i]=j;}
   perms.push_back(q);
 }while(next_permutation(p.begin(),p.end()));
 vector<U> reps;while(!valid.empty()){
  U x=*valid.begin(),mn=x;vector<U> orb;
  for(auto a:perms)for(auto b:perms){U y=0;for(int i=0;i<6;i++)for(int j=0;j<6;j++)if(x>>bit(i,j)&1)y|=1ULL<<bit(a[i],b[j]);orb.push_back(y);mn=min(mn,y);}
  sort(orb.begin(),orb.end());orb.erase(unique(orb.begin(),orb.end()),orb.end());for(U y:orb){if(valid.erase(y)!=1){cerr<<"BAD ORBIT";return 1;}}
  reps.push_back(mn);
 }
 sort(reps.begin(),reps.end());ofstream f("mub_multi_reps.txt");for(U x:reps)f<<x<<"\n";cerr<<"orbits "<<reps.size()<<"\n";
}
