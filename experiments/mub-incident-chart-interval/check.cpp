#include <array>
#include <vector>
#include <cstdint>
#include <iostream>
#include <algorithm>
#include <cmath>
#include <cassert>
#include <limits>
#include <cstdlib>
using i64=int64_t; using i128=__int128_t; using u128=__uint128_t;
// Fixed-point interval endpoints represent exact signed integers divided by S.
// Every arithmetic result is rounded outward; intermediate products use signed 128-bit.
constexpr i64 S=1LL<<30;
i64 narrow(i128 n){assert(n>=INT64_MIN&&n<=INT64_MAX);return i64(n);}
struct I{ i64 l,r; I(i64 l=0,i64 r=0):l(l),r(r){} };
I Z(0,0),U(S,S),N(-S,S);
i64 fd(i128 a,i128 b){assert(b); if(b<0){a=-a;b=-b;} auto q=a/b; if(a<0&&a%b) --q; assert(q>=INT64_MIN&&q<=INT64_MAX);return i64(q);}
i64 cd(i128 a,i128 b){return narrow(-i128(fd(-a,b)));}
I operator+(I a,I b){return {narrow(i128(a.l)+b.l),narrow(i128(a.r)+b.r)};}
I operator-(I a){return {narrow(-i128(a.r)),narrow(-i128(a.l))};}
I operator-(I a,I b){return a+-b;}
I sm(I a,i64 k){return k>=0?I(narrow(i128(a.l)*k),narrow(i128(a.r)*k)):I(narrow(i128(a.r)*k),narrow(i128(a.l)*k));}
I Q(i64 n){return {narrow(i128(n)*S),narrow(i128(n)*S)};}
I operator*(I a,I b){i128 p1=i128(a.l)*b.l,p2=i128(a.l)*b.r,p3=i128(a.r)*b.l,p4=i128(a.r)*b.r;return {fd(std::min({p1,p2,p3,p4}),S),cd(std::max({p1,p2,p3,p4}),S)};}
I sq(I a){i128 p=i128(a.l)*a.l,q=i128(a.r)*a.r;return {fd(a.l<=0&&a.r>=0?0:std::min(p,q),S),cd(std::max(p,q),S)};}
I operator/(I a,I b){assert(b.l>0||b.r<0);return {std::min({fd(i128(a.l)*S,b.l),fd(i128(a.l)*S,b.r),fd(i128(a.r)*S,b.l),fd(i128(a.r)*S,b.r)}),std::max({cd(i128(a.l)*S,b.l),cd(i128(a.l)*S,b.r),cd(i128(a.r)*S,b.l),cd(i128(a.r)*S,b.r)})};}
i64 fs(i128 n){assert(n>=0);assert(n<=i128(INT64_MAX-2)*(INT64_MAX-2)); i64 q=(i64)std::sqrt((long double)n);while(i128(q)*q>n)--q;while(i128(q+1)*(q+1)<=n)++q;return q;}
I root(I a){assert(a.r>=0);i64 l=fs(i128(std::max<i64>(0,a.l))*S), r=fs(i128(a.r)*S);if(i128(r)*r<i128(a.r)*S)++r;return {l,r};}
bool inter(I &a,I b){a.l=std::max(a.l,b.l);a.r=std::min(a.r,b.r);return a.l<=a.r;}
bool eq(I a,I b){return inter(a,b);}
bool zero(I a){return a.l<=0&&0<=a.r;}
struct Cx{I r,i; Cx(I r=I(),I i=I()):r(r),i(i){}};
Cx operator+(Cx a,Cx b){return {a.r+b.r,a.i+b.i};}
Cx operator-(Cx a){return {-a.r,-a.i};}
Cx operator-(Cx a,Cx b){return a+-b;}
Cx cj(Cx a){return {a.r,-a.i};}
Cx operator*(Cx a,I b){return {a.r*b,a.i*b};}
Cx operator*(Cx a,Cx b){return {a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};}
I norm(Cx a){return sq(a.r)+sq(a.i);}
Cx cr(I a){return {a,Z};}
bool clip(Cx &a){return inter(a.r,N)&&inter(a.i,N);}
// Exact inverse of Re(h^3)=4x^3-3x for h on the principal arc x>=1/2.
// Floating trigonometry only proposes an integer; monotone integer cubic
// comparisons determine the directed endpoint.
i128 cub(i64 x){return 4*i128(x)*x*x-3*i128(x)*S*S;}
i64 rootFloor(i64 k){
 assert(k>=-S&&k<=S);
 i64 x=std::clamp<i64>((i64)(std::cos(std::acos((long double)k/S)/3)*S),S/2,S);
 i128 target=i128(k)*S*S;
 while(cub(x)>target){assert(x>S/2);--x;}
 while(x<S&&cub(x+1)<=target)++x;
 return x;
}
I principalRootRe(I k){
 assert(k.l>=-S&&k.r<=S);
 i64 l=rootFloor(k.l),r=rootFloor(k.r);
 if(cub(r)<i128(k.r)*S*S)++r;
 return {l,r};
}
bool directPossible(Cx k,Cx d,Cx f,Cx lam,I a,I b,I c,I e,I t,I s,I v,I u,I Mre,I Mim,I B,I D,Cx X,Cx Y){
 if(!clip(k))return false;
 I xr=principalRootRe(k.r),ya=root(U-sq(xr));
 // The principal root has x>=1/2, so its imaginary sign is the sign of Im k
 // except the shared cube-root endpoints. Keep both signs when zero is possible.
 I half(-S/2,-S/2);I wim=root(I(3*S/4,3*S/4));
 Cx w(half,wim),w2(half,-wim);
 for(int sg:{-1,1}){
  if(sg>0&&k.i.r<0)continue;
  if(sg<0&&k.i.l>0)continue;
  Cx h0(xr,sm(ya,sg));
  for(Cx h:{h0,h0*w,h0*w2}){
   if(!clip(h))continue;
   I A=Mre+sm((X*h).r,2),F=Mim+sm((Y*h).r,2);
   if(!eq(sq(A)+sq(B),Q(6))||!eq(sq(D)+sq(F),Q(6)))continue;
   Cx A1=cr(c)+d*e+h*(cr(a)+f*b)+lam*cj(h)*(cr(U)+cj(d)*cj(f));
   Cx B1=cr(-v)+d*u+h*(cr(t)-f*s);
   Cx D1=cr(u)+d*v-h*(cr(s)+f*t);
   Cx F1=cr(e)-d*c+h*(f*a-cr(b))+lam*cj(h)*(cj(f)-cj(d));
   if(!zero((A1*cj(B1)).i)||!zero((D1*cj(F1)).i))continue;
   if(!eq(norm(A1)+norm(B1),Q(6))||!eq(norm(D1)+norm(F1),Q(6)))continue;
   return true;
  }
 }
 return false;
}
using Box=std::array<I,4>;
int prune(const Box &box,int sg1,int sg2,int sgT){
 I a=box[0],b=box[1],c=box[2],e=box[3];
 I m2=sq(a)+sq(b),n2=sq(c)+sq(e);
 if(m2.r<=9*S/64&&n2.r<=9*S/64)return 0;
 I ab=a*b,ce=c*e, C=ab+sm(root(m2+sq(ab)),sg1),E=ce+sm(root(n2+sq(ce)),sg2);
 if(!inter(C,sg1>0?I(S/4,S):I(-S,-S/4)))return 1;
 if(!inter(E,sg2>0?I(0,S):I(-S,0)))return 1;
 I ca=sm(C,sg1),ea=sm(E,sg2);
 if(ca.r<ea.l)return 1;
 // Enforce |E| <= |C| by tightening intervals
 ca.l=std::max(ca.l,ea.l);ea.r=std::min(ea.r,ca.r);
 C=sm(ca,sg1);E=sm(ea,sg2);
 I si=root(U-sq(C)),ti=sm(root(U-sq(E)),sgT);
 I t=root(U-sq(a)),s=root(U-sq(b)),v=root(U-sq(c)),u=root(U-sq(e));
 Cx d(C,si),f(E,ti);
 I Mre=t*v+s*u+a*c+b*e,Mim=t*u-s*v+a*e-b*c;
 I B=-v*a+u*b+t*c-s*e,D=u*a+v*b-s*c-t*e;
 if(!inter(B,I(-2*S,2*S))||!inter(D,I(-2*S,2*S)))return 2;
 if(!inter(Mre,I(-2*S,2*S))||!inter(Mim,I(-2*S,2*S)))return 2;
 I Aabs=root(Q(6)-sq(B)),Fabs=root(Q(6)-sq(D));
 Cx X=cr(U)+cj(d)*f,Y=f-cj(d);
 I CE=C*E,ST=si*ti,sx=sm(U+CE+ST,2),sy=sm(U-CE+ST,2);
 if(!inter(sx,I(3*S/40,4*S))||!inter(sy,I(3*S/40,4*S)))return 3;
 // tighten normalized ellipse coefficient component ranges
 if(!inter(X.r,I(0,2*S)))return 3;
 Cx m=cr(a)+d*b,n=cr(c)+f*e;
 Cx lam=(d*m)*(Q(-1)/C);
 if(!clip(lam))return 4;
 Cx kl=n*C,kr=(d*cj(f)*m)*E;
 // Once E is nonzero, also prune by direct exact inversion of the physical cubic.
 if(!zero(E) && ca.r-ca.l<S/8 && ea.r-ea.l<S/8){
  Cx lv=(f*n)*(Q(-1)/E);
  if(!clip(lv))return 13;
  Cx k=lam*cj(lv);
  if(!directPossible(k,d,f,lam,a,b,c,e,t,s,v,u,Mre,Mim,B,D,X,Y))return 13;
 }
 int last=5;
 for(int ga:{-1,1})for(int gf:{-1,1}){
   I RA=sm(Aabs,ga)-Mre,RF=sm(Fabs,gf)-Mim;
   if(!eq(sq(RA)/sm(sx,4)+sq(RF)/sm(sy,4),U)){last=5;continue;}
   Cx h=cj(X)*(RA/sm(sx,2))+cj(Y)*(RF/sm(sy,2));
   if(!clip(h)){last=6;continue;}
   if(!eq(norm(h),U)){last=7;continue;}
   Cx lc=kl*(h*h*h);
   if(!eq(lc.r,kr.r)||!eq(lc.i,kr.i)){last=8;continue;}
   Cx A1=cr(c)+d*e+h*(cr(a)+f*b)+lam*cj(h)*(cr(U)+cj(d)*cj(f));
   Cx B1=cr(-v)+d*u+h*(cr(t)-f*s);
   Cx D1=cr(u)+d*v-h*(cr(s)+f*t);
   Cx F1=cr(e)-d*c+h*(f*a-cr(b))+lam*cj(h)*(cj(f)-cj(d));
   if(!zero((A1*cj(B1)).i)){last=9;continue;}
   if(!zero((D1*cj(F1)).i)){last=10;continue;}
   if(!eq(norm(A1)+norm(B1),Q(6))){last=11;continue;}
   if(!eq(norm(D1)+norm(F1),Q(6))){last=12;continue;}
   return -1;
 }
 return last;
}
struct Node{Box b;int depth;};
int main(int argc,char** argv){
 assert(argc==6); int sign1=std::atoi(argv[1]),sign2=std::atoi(argv[2]),signT=std::atoi(argv[3]),maxD=std::atoi(argv[4]); unsigned long long cap=std::strtoull(argv[5],nullptr,10);
 std::vector<Node> stack; stack.push_back({{I(0,S),N,N,N},0});
 unsigned long long count=0,unresolved=0;int depmax=0; std::array<unsigned long long,14> reasons{};
 while(!stack.empty()){
   Node nd=stack.back();stack.pop_back(); count++;
   int why=prune(nd.b,sign1,sign2,signT);
   if(why>=0){reasons[why]++;continue;}
   if(nd.depth>=maxD){unresolved++; std::cout<<"unresolved";for(auto a:nd.b)std::cout<<" ["<<(double)a.l/S<<","<<(double)a.r/S<<"]";std::cout<<"\n";if(unresolved>=5)break;continue;}
   int i=nd.depth%4; i64 l=nd.b[i].l,r=nd.b[i].r,m=narrow(i128(l)+r)/2;
   assert(l<m&&m<r); Node a=nd,b=nd;a.b[i].r=m;b.b[i].l=m;a.depth++;b.depth++;
   stack.push_back(b);stack.push_back(a);depmax=std::max(depmax,a.depth);
   if(count>=cap)break;
   if(count%10000000==0)std::cerr<<"progress "<<count<<" remaining "<<stack.size()<<" depth "<<depmax<<"\n";
 }
 std::cout<<"branch "<<sign1<<" "<<sign2<<" "<<signT<<" nodes "<<count<<" depth "<<depmax<<" unresolved "<<unresolved<<" stack "<<stack.size()<<" leaves";
 for(auto r:reasons)std::cout<<" "<<r;std::cout<<"\n";
 if(unresolved||!stack.empty())return 1;
 unsigned long long leaves=0; for(auto r:reasons)leaves+=r; assert(2*leaves==count+1);
 return 0;
}
