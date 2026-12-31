#include<bits/stdc++.h>
using namespace std; using U=uint64_t;
int P[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}},M[3][2]={{0,5},{1,4},{2,3}},opp[6]={5,4,3,2,1,0};
int ix[4][4],vm[6],parity[8];
struct Profile{int S,alts,eq;bool mult;};vector<Profile> dom[8][64];
int sign(int x){return (x>0)-(x<0);} 
int get(int S,int j){return (S>>(2*j)&3)-1;}
int scode(int S[4]){int m=0;for(int j=0;j<4;j++)m|=(S[j]+1)<<(2*j);return m;}
bool forest(int mask){int n=__builtin_popcount((unsigned)mask);if(n<3)return true;if(n>3)return false;int d[4]={};for(int k=0;k<6;k++)if(mask>>k&1)d[P[k][0]]++,d[P[k][1]]++;sort(d,d+4);return d[0]==1&&d[1]==1&&d[2]==2&&d[3]==2;}
void add(int code,int e,Profile p){
  for(int a=1;a<8;a++)if(p.alts>>a&1){int ee=e^parity[code]^parity[a]; if(make_pair(__builtin_popcount((unsigned)ee),ee)<make_pair(__builtin_popcount((unsigned)e),e))return;}
  if(p.mult)for(int m=0;m<3;m++)if((p.eq>>m&1) && (parity[code]>>M[m][0]&1))if(!(e>>M[m][0]&1)&&!(e>>M[m][1]&1))return; // residual-plane theorem minimal necessary
  for(auto a:dom[code][e])if(a.S==p.S&&a.alts==p.alts&&a.eq==p.eq)return;
  dom[code][e].push_back(p);
}
void init(){
 for(int i=0;i<6;i++){ix[P[i][0]][P[i][1]]=ix[P[i][1]][P[i][0]]=i;vm[i]=(1<<P[i][0])|(1<<P[i][1]);}
 for(int code=1;code<8;code++){
  int s[4]={1};for(int i=1;i<4;i++)s[i]=code>>(i-1)&1?-1:1;
  for(int k=0;k<6;k++)if(s[P[k][0]]!=s[P[k][1]])parity[code]|=1<<k;
  int sum=accumulate(s,s+4,0);
  for(int e=0;e<64;e++){
   vector<int>N[4];for(int k=0;k<6;k++)if(e>>k&1){N[P[k][0]].push_back(P[k][1]);N[P[k][1]].push_back(P[k][0]);}
   array<int,4> order={0,1,2,3};do{
    if(sum==0){if(s[order[0]]!=s[order[3]])continue;}
    else if(s[order[3]]!=sign(-sum))continue; // sum=+2 singleton -1, vice versa
    int rank[4];for(int i=0;i<4;i++)rank[order[i]]=i;
    int S[4]={};for(int j=0;j<4;j++){
      int ss=0,n=N[j].size();if(n==3)ss=-s[j];else if(n==1)ss=s[N[j][0]];else if(n==2)ss=s[rank[N[j][0]]>rank[N[j][1]]?N[j][0]:N[j][1]];
      S[j]=-s[j]*ss;
    }
    add(code,e,{scode(S),1<<code,0,false});
   }while(next_permutation(order.begin(),order.end()));
   if(sum!=0)continue;
   for(int m=-1;m<3;m++)for(int orient=0;orient<(m<0?1:2);orient++){
    int p[4]={1,1,1,1};if(m>=0){
      int a=M[m][orient],b=M[m][1-orient];
      if(s[P[a][0]]==s[P[a][1]]||s[P[b][0]]==s[P[b][1]])continue;
      p[P[a][0]]=p[P[a][1]]=2;
    }
    int alts=0;for(int w=1;w<8;w++){int t=p[0];for(int j=1;j<4;j++)t+=(w>>(j-1)&1?-1:1)*p[j];if(t==0)alts|=1<<w;}
    assert(alts>>code&1);
    int S[4]={};for(int j=0;j<4;j++){int t=0;for(int k:N[j])t+=s[k]*p[k];S[j]=-s[j]*sign(t);}
    add(code,e,{scode(S),alts,m<0?7:1<<m,true});
   }
  }
 }
}
struct Combo{Profile p[6];int mult;};
vector<Combo> combo(int code[6],int e[6],int must){
  vector<pair<Profile,Profile>> m[3];
  for(int a=0;a<3;a++){
   int i=M[a][0],j=M[a][1];
   for(auto p:dom[code[i]][e[i]])if(!(must>>i&1)||p.mult)for(auto q:dom[code[j]][e[j]])if((!(must>>j&1)||q.mult)&&p.S==q.S)m[a].push_back({p,q});
   if(m[a].empty())return {};
  }
  vector<Combo> ans;
  for(auto a:m[0])for(auto b:m[1])for(auto c:m[2]){
   int mult=(a.first.mult<<0)|(a.second.mult<<5)|(b.first.mult<<1)|(b.second.mult<<4)|(c.first.mult<<2)|(c.second.mult<<3);
   if(!forest(mult))continue;
   bool ok=true;for(int j=0;j<4;j++){int x=get(a.first.S,j),y=get(b.first.S,j),z=get(c.first.S,j);if(min({x,y,z})>=0||max({x,y,z})<=0){ok=false;break;}}
   if(!ok)continue;
   Combo q;q.p[0]=a.first;q.p[5]=a.second;q.p[1]=b.first;q.p[4]=b.second;q.p[2]=c.first;q.p[3]=c.second;q.mult=mult;ans.push_back(q);
  }
  return ans;
}
bool allowed(Combo a,Combo b){
 for(int i=0;i<6;i++){
  for(int w=1;w<8;w++)if(a.p[i].alts>>w&1){
   int n=0;for(int j=0;j<6;j++){
    bool ok=false;for(int v=1;v<8;v++)if(b.p[j].alts>>v&1)if((parity[w]>>j&1)==(parity[v]>>i&1)){ok=true;break;}
    n+=!ok;
   }
   if(n<2)return false;
  }
  if(a.p[i].mult)for(int k=0;k<3;k++)if(a.p[i].eq>>k&1){
   bool bad=false;
   for(int j:M[k]){
    bool ok=false;for(int v=1;v<8;v++)if(b.p[j].alts>>v&1)if(parity[v]>>i&1){ok=true;break;} // row parity - on equal-pair edge
    bad|=!ok;
   }
   if(!bad)return false;
  }
 }
 return true;
}
int main(){
 init();ifstream f("mub_multi_reps.txt");ofstream out("mub_multi_survivors_lex.txt");
 U x;int n=0;int64_t nontriv=0,one=0,two=0,passed=0,combos=0;map<int,int> counts;
 while(f>>x){
  int E[6]={},F[6]={},R[6]={},C[6]={},mustR=0,mustC=0;
  for(int i=0;i<6;i++)for(int j=0;j<6;j++)if(x>>(6*i+j)&1){E[i]|=1<<j;F[j]|=1<<i;R[i]|=vm[j];C[j]|=vm[i];}
  for(int i=0;i<6;i++){if(R[i]&~R[opp[i]])mustR|=1<<i;if(C[i]&~C[opp[i]])mustC|=1<<i;}
  for(int A=0;A<3;A++)for(int B=0;B<3;B++){
   int m=0;for(int a=0;a<2;a++)for(int b=0;b<2;b++)if(x>>(6*M[A][a]+M[B][b])&1)m|=1<<(2*a+b);
   if(m==3)mustR|=1<<M[A][0];if(m==12)mustR|=1<<M[A][1];
   if(m==5)mustC|=1<<M[B][0];if(m==10)mustC|=1<<M[B][1];
  }
  for(int g=0;g<512;g++){
   int ar[6]={},ac[6]={};for(int i=0;i<3;i++)ar[i]=(g>>(3*i))&7;
   for(int p=3;p<6;p++){int i=P[p][0],j=P[p][1],q=ix[0][i],r=ix[0][j];ar[p]=ar[q]^ar[r]^((E[p]^E[q]^E[r])&7);}
   bool ok=true;for(int a:ar)if(!a){ok=false;break;}if(!ok)continue;
   for(int j=0;j<6;j++){for(int i=0;i<3;i++)if((parity[ar[i]]^E[i])>>j&1)ac[j]|=1<<i;if(!ac[j]){ok=false;break;}}
   if(!ok)continue;
   nontriv++;
   auto A=combo(ar,E,mustR);if(A.empty())continue;one++;
   auto B=combo(ac,F,mustC);if(B.empty())continue;two++;
   bool yes=false;
   for(auto a:A)for(auto b:B){
    if(!a.mult&&!b.mult)continue; // solved all unique
    if(!allowed(a,b)||!allowed(b,a))continue;
    yes=true;combos++;
    out<<x<<" "<<g<<" "<<a.mult<<" "<<b.mult;
    for(auto p:a.p)out<<" "<<p.S<<" "<<p.alts<<" "<<p.eq;
    for(auto p:b.p)out<<" "<<p.S<<" "<<p.alts<<" "<<p.eq;
    out<<"\n";
   }
   if(yes){passed++;counts[__builtin_popcountll(x)]++;}
  }
  if(++n%1000==0)cerr<<"at "<<n<<" nontriv "<<nontriv<<" row "<<one<<" both "<<two<<" pass "<<passed<<" combos "<<combos<<"\n";
 }
 cerr<<"TOTAL "<<n<<" "<<nontriv<<" "<<one<<" "<<two<<" "<<passed<<" "<<combos<<"\n";for(auto p:counts)cerr<<p.first<<":"<<p.second<<" ";cerr<<"\n";
}
