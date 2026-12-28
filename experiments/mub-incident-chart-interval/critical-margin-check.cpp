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

struct Row{I a,b,c;};
I mag(I a){return a.l<=0&&a.r>=0?I(0,std::max(-a.l,a.r)):a.r<0?-a:a;}
constexpr i64 D=3*S/2;
Row row(Cx A,Cx B,int sign){
 // A and B actual magnitudes <=2 and <=4 respectively, no need to divide.
 Cx g=A*cj(B);return {sm(g.r,2),sm(g.i,-2*sign),norm(A)+norm(B)-Q(6)+I(-D,D)};
}
bool possible(const std::array<Row,4>& rs){
 for(auto r:rs)if(sq(r.c).l>(sq(r.a)+sq(r.b)).r)return false;
 int bi=-1;I best,xx,yy; i64 score=S/1024;
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
   auto r=rs[i],s=rs[j];I det=r.a*s.b-s.a*r.b;
   I X=r.b*s.c-s.b*r.c,Y=s.a*r.c-r.a*s.c;
   if(!eq(sq(X)+sq(Y),sq(det)))return false;
   i64 sc=mag(det).l;
   if(sc>score){score=sc;bi=i;best=det;xx=X;yy=Y;}
   for(int k=j+1;k<4;k++)if(!zero(rs[k].c*det+rs[k].a*X+rs[k].b*Y))return false;
 }
 if(bi>=0){
   I x=xx/best,y=yy/best;
   if(!inter(x,N)||!inter(y,N)||!eq(sq(x)+sq(y),U))return false;
   for(auto r:rs)if(!zero(r.c+r.a*x+r.b*y))return false;
 }
 return true;
}
using Box=std::array<I,2>;
Cx Iunit(Z,U),one(U,Z);
int prune(const Box &box,int ep,int sy,int sw){
 I x=box[0],z=box[1],y=sm(root(U-sq(x)),sy),w=sm(root(U-sq(z)),sw);
 Cx h(x,y),eta(z,w),hc=cj(h),ec=cj(eta);
 Cx P0=cr(U+sm(x,2)),Q0=cr(U+sm(x,2*ep)),R0(Z,U-sm(y,2*ep)),S0(Z,-U-sm(y,2));
 I allowed(6*S-D,6*S+D);
 if(!eq(norm(P0+ec*Q0),allowed)||!eq(norm(eta*R0+S0),allowed))return 0;
 Cx A0=hc*(one-ec*Q(ep)), B0=Iunit*(h-one)+ec*(-one+h*Q(ep));
 Cx A1=hc*(eta*Q(ep)-one),B1=eta*(one-Iunit*h*Q(ep))-h+Iunit;
 Cx A2=h*(one-ec*Q(ep)),B2=Iunit*(hc-one)+ec*(one-hc*Q(ep));
 Cx A3=h*(one-eta*Q(ep)),B3=eta*(one+Iunit*hc*Q(ep))-hc-Iunit;
 std::array<Row,4> rs{row(A0,B0,1),row(A1,B1,1),row(A2,B2,-1),row(A3,B3,-1)};
 if(!possible(rs))return 1;
 return -1;
}
struct Node{Box b;int depth;};
int main(int argc,char** argv){
 assert(argc==5);int ep=std::atoi(argv[1]),sy=std::atoi(argv[2]),sw=std::atoi(argv[3]),maxD=std::atoi(argv[4]);
 std::vector<Node> stack;stack.push_back({{N,N},0});unsigned long long count=0,unresolved=0;int depmax=0;std::array<unsigned long long,2> reason{};
 while(!stack.empty()){Node nd=stack.back();stack.pop_back();count++;int i=prune(nd.b,ep,sy,sw);
 if(i>=0){reason[i]++;continue;}
 if(nd.depth>=maxD){unresolved++;std::cout<<"unresolved "<<nd.b[0].l<<" "<<nd.b[0].r<<" "<<nd.b[1].l<<" "<<nd.b[1].r<<"\n";break;}
 int k=nd.depth%2;i64 l=nd.b[k].l,r=nd.b[k].r,m=narrow(i128(l)+r)/2;assert(l<m&&m<r);
 Node a=nd,b=nd;a.b[k].r=m;b.b[k].l=m;a.depth++;b.depth++;stack.push_back(b);stack.push_back(a);depmax=std::max(depmax,a.depth);}
 std::cout<<"branch "<<ep<<" "<<sy<<" "<<sw<<" nodes "<<count<<" depth "<<depmax<<" unresolved "<<unresolved<<" stack "<<stack.size()<<" leaves "<<reason[0]<<" "<<reason[1]<<"\n";
 if(unresolved||!stack.empty())return 1;assert(2*(reason[0]+reason[1])==count+1);return 0;
}
