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
constexpr i64 S=1LL<<26;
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
I operator/(I a,I b){assert(b.l>0||b.r<0);if(b.r<0){a=-a;b=-b;}if(a.l>=0)return {fd(i128(a.l)*S,b.r),cd(i128(a.r)*S,b.l)};if(a.r<=0)return {fd(i128(a.l)*S,b.l),cd(i128(a.r)*S,b.r)};return {fd(i128(a.l)*S,b.l),cd(i128(a.r)*S,b.l)};}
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
struct Row{I a,b,c;};
bool row(Cx p,Cx q,Row &out){I lim(-6*S,6*S);if(!inter(p.r,lim)||!inter(p.i,lim)||!inter(q.r,lim)||!inter(q.i,lim))return false;I np=norm(p),nq=norm(q);if(!inter(np,I(0,36*S))||!inter(nq,I(0,36*S)))return false;Cx z=p*cj(q);if(!inter(z.r,I(-36*S,36*S))||!inter(z.i,I(-36*S,36*S)))return false;out={sm(z.r,2),sm(z.i,-2),np+nq-Q(6)};return true;}
void rowsPM(Cx pr,Cx pi,Cx qr,Cx qi,Row &avg,Row &diff){
 Cx A=pr*cj(qr)+pi*cj(qi), B=pi*cj(qr)-pr*cj(qi),D=pr*cj(pi)+qr*cj(qi);
 avg={sm(A.r,2),sm(B.r,-2),norm(pr)+norm(pi)+norm(qr)+norm(qi)-Q(6)};
 diff={-B.i,-A.i,D.i};
}
I mag(I a){return a.l<=0&&a.r>=0?I(0,std::max(-a.l,a.r)):a.r<0?-a:a;}
bool rowUnit(Row r){return sq(r.c).l<=(sq(r.a)+sq(r.b)).r;}
bool pairTest(Row r,Row s,I &x,I &y){
 I det=r.a*s.b-s.a*r.b;
 I X=r.b*s.c-s.b*r.c,Y=s.a*r.c-r.a*s.c;
 if(!eq(sq(X)+sq(Y),sq(det)))return false;
 if(mag(det).l>S/1024){
  if(!inter(x,X/det)||!inter(y,Y/det)||!eq(sq(x)+sq(y),U))return false;
 }
 return true;
}
bool twistPossible(const std::array<Row,6>& rs,I &x,I &y){
 for(auto r:rs)if(!rowUnit(r)||!zero(r.c+r.a*x+r.b*y))return false;
 // Apply best guaranteed determinant pair before all remaining pair tests.
 i64 score=S/1024;int bi=-1,bj=-1;
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){
   I det=rs[i].a*rs[j].b-rs[j].a*rs[i].b;
   i64 sc=mag(det).l;
   if(sc>score){score=sc;bi=i;bj=j;}
 }
 if(bi>=0){
  if(!pairTest(rs[bi],rs[bj],x,y))return false;
  for(auto r:rs)if(!zero(r.c+r.a*x+r.b*y))return false;
 } else {
  // No guaranteed invertible row pair; all pair circle tests remain necessary.
  for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)
    if(!pairTest(rs[i],rs[j],x,y))return false;
 }
 // Iterate interval affine strip propagation, only divide when denominator excludes zero.
 for(int iteration=0;iteration<2;iteration++){
  for(auto r:rs){
   if(mag(r.a).l>S/1024&&!inter(x,(-r.c-r.b*y)/r.a))return false;
   if(mag(r.b).l>S/1024&&!inter(y,(-r.c-r.a*x)/r.b))return false;
  }
  if(!eq(sq(x)+sq(y),U))return false;
  I bx=root(U-sq(y)),by=root(U-sq(x));
  I ax=x.l>=0?bx:x.r<=0?-bx:I(-bx.r,bx.r),ay=y.l>=0?by:y.r<=0?-by:I(-by.r,by.r);
  if(!inter(x,ax)||!inter(y,ay))return false;
 }
 // One chosen Cramer pair, or each possible pair if no determinant is known.
 if(bi>=0){
   auto r=rs[bi],s=rs[bj];I D=r.a*s.b-s.a*r.b;
   I X=r.b*s.c-s.b*r.c,Y=s.a*r.c-r.a*s.c;
   for(int k=0;k<6;k++)if(k!=bi&&k!=bj&&!zero(rs[k].c*D+rs[k].a*X+rs[k].b*Y))return false;
 }else{
   for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){
    auto r=rs[i],s=rs[j];I D=r.a*s.b-s.a*r.b;
    I X=r.b*s.c-s.b*r.c,Y=s.a*r.c-r.a*s.c;
    for(int k=j+1;k<6;k++)if(!zero(rs[k].c*D+rs[k].a*X+rs[k].b*Y))return false;
   }
 }
 return true;
}
Cx timesI(Cx z){return {-z.i,z.r};}
Cx minusI(Cx z){return {z.i,-z.r};}
Cx cprod(I x,I y){return cr(x*y);}
struct Shape{
 I a,b,c,e,t,s,v,u,C,E; Cx d,f,lam,m,n,kl,kr;
};
bool shapePhasePossible(const Shape &s,Cx h){
 if(!clip(h))return false;
 if(!eq(norm(h),U))return false;
 I a=s.a,b=s.b,c=s.c,e=s.e,t=s.t,u=s.u,v=s.v,ss=s.s;
 Cx d=s.d,f=s.f,la=s.lam;
 Cx hf=h*f,dh=cj(d)*h;
 Cx P0(a*c+t*v+sm(h.r,2),t*c-v*a);
 Cx Q0(b*e+ss*u+sm((dh*f).r,2),u*b-ss*e);
 Cx R0(u*a-t*e,a*e+t*u+sm(hf.r,2));
 Cx S0(-ss*c+v*b,-(b*c+ss*v+sm(dh.r,2)));
 std::array<Row,6> rs; I tx=N,ty=N;
 if(!row(P0,Q0,rs[0])||!row(R0,S0,rs[1])||!rowUnit(rs[0])||!rowUnit(rs[1])||!pairTest(rs[0],rs[1],tx,ty))return false;
 Cx Pr=cr(c)+h*a+la*cj(h),Pi=h*t-cr(v);
 Cx Qr=d*e+hf*b+la*cj(h)*cj(d)*cj(f),Qi=d*u-hf*ss;
 Cx Rr=cr(u)-hf*t,Ri=cr(e)+hf*a+la*cj(h)*cj(f);
 Cx Sr=-(h*ss)+d*v,Si=-(d*c+h*b+la*cj(h)*cj(d));
 // modes + are divided by p, modes - by conj p, preserving norms/cross terms.
 rowsPM(Pr,Pi,Qr,Qi,rs[2],rs[4]);
 rowsPM(Rr,Ri,Sr,Si,rs[3],rs[5]);
 if(!twistPossible(rs,tx,ty))return false;
 // Actual third relative edge covariance constraint; all four modes are literal
 // mass-six coefficients after removal of a common unit phase at each frequency.
 Cx eta(tx,ty);
 Cx za=Pr+timesI(Pi)+cj(eta)*(Qr+timesI(Qi));
 Cx zb=eta*(Rr+timesI(Ri))+(Sr+timesI(Si));
 Cx wa=cj(Pr)+timesI(cj(Pi))+cj(eta)*(cj(Qr)+timesI(cj(Qi)));
 Cx wb=eta*(cj(Rr)+timesI(cj(Ri)))+(cj(Sr)+timesI(cj(Si)));
 I lim=root(Q(6)); I both(-lim.r,lim.r);
 for(Cx *v:{&za,&zb,&wa,&wb})if(!inter(v->r,both)||!inter(v->i,both)||!eq(norm(*v),Q(6)))return false;
 Cx L=za*cj(zb)+wa*cj(wb);
 I c2=norm(L);
 // Gauge-free sign of third directed covariance in a CYCLIC tournament.
 Cx z0=P0+cj(eta)*Q0,w0=eta*R0+S0;
 Cx BA=z0*Q(6)-(za*wa)*cj(z0),BB=w0*Q(6)-(zb*wb)*cj(w0);
 I signedW=(L*cj(BA)*BB).r;
 if((s.C.l>0&&signedW.r<0)||(s.C.r<0&&signedW.l>0))return false;
 // strict physical third-edge floor/ceiling; use closed outward enclosures
 // so neither genuine endpoint can be lost through finite-grid rounding.
 return eq(c2,I(fd(i128(144)*S,40000),cd(i128(144)*1999999*1999999*S,i128(2000000)*2000000))) && c2.l<=sm(sq(s.E),144).r;
}
// Stereographic parameter x in [-1,1] for a=2x/(1+x²), t=(1-x²)/(1+x²)>=0.
// The first is monotone, the second decreases with |x|. Evaluate exact endpoint rational expressions.
I aAt(i64 j){i128 num=2*i128(j)*S*S,den=i128(S)*S+i128(j)*j;return {fd(num,den),cd(num,den)};}
I tAt(i64 j){i128 num=i128(S)*(i128(S)*S-i128(j)*j),den=i128(S)*S+i128(j)*j;return {fd(num,den),cd(num,den)};}
I amap(I x){return {aAt(x.l).l,aAt(x.r).r};}
I tmap(I x){I m=mag(x);return {tAt(m.r).l,tAt(m.l).r};}
I cvAbs(I a,I b,int sg){
 I ab=a*b;return root(sq(a)+sq(b)+sq(ab))+sm(ab,sg);
}
I covRange(I a,I b,int sg){
 I out=cvAbs(a,b,sg);
 // F=abs(C)=sqrt((1+b²)a²+b²)+sg*a*b separately convex.
 // Its maximum on rectangle occurs at a corner.
 i64 hi=0;for(i64 x:{a.l,a.r})for(i64 y:{b.l,b.r})hi=std::max(hi,cvAbs(I(x,x),I(y,y),sg).r);
 // F sqrt(1+b²)>=|b|, and likewise with a, by completing covariance square.
 I ax=mag(a),bx=mag(b);
 I al=I(ax.l,ax.l)/root(U+sq(I(ax.l,ax.l))),bl=I(bx.l,bx.l)/root(U+sq(I(bx.l,bx.l)));
 out.l=std::max({out.l,i64(0),al.l,bl.l});out.r=std::min(out.r,hi);
 assert(out.l<=out.r);return out;
}
i64 floorC=S/250,floorE=0;
using Box=std::array<I,4>;

bool arcPossible(const Shape &s,I x,int sign,Cx rot,int depth,int maxDepth){
 I y=sm(root(U-sq(x)),sign);Cx h=Cx(x,y)*rot;
 if(!shapePhasePossible(s,h))return false;
 if(depth>=maxDepth||x.r-x.l<=1)return true;
 i64 mid=narrow(i128(x.l)+x.r)/2;
 if(mid==x.l||mid==x.r)return true;
 return arcPossible(s,I(x.l,mid),sign,rot,depth+1,maxDepth)||arcPossible(s,I(mid,x.r),sign,rot,depth+1,maxDepth);
}
int prune(const Box &box,int sg1,int sg2,int sgT,int sgMean){
 // Both direct sine cap coordinates, nonnegative handedness and |C|>=|E|.
 I si=box[0],ti=box[2];
 if(si.l>ti.r)return 1;
 si.r=std::min(si.r,ti.r);ti.l=std::max(ti.l,si.l);
 I ca=root(U-sq(si)),ea=root(U-sq(ti));
 I cap(fd(i128(63)*S,65),cd(i128(1999999)*S,2000000));
 if(!inter(ca,cap)||!inter(ea,cap)||ca.r<ea.l)return 1;
 ca.l=std::max(ca.l,ea.l);ea.r=std::min(ea.r,ca.r);
 I a=amap(box[1]),c=amap(box[3]),t=tmap(box[1]),v=tmap(box[3]);
 I ra=root(sq(ca)-(U-sq(ca))*sq(a)),rc=root(sq(ea)-(U-sq(ea))*sq(c));
 I b=sm(-ca*a+ra,sg1),e=sm(-ea*c+sm(rc,sgMean),sg2);
 if(!inter(b,N)||!inter(e,N))return 4;
 I ss=root(U-sq(b)),u=root(U-sq(e)),C=sm(ca,sg1),E=sm(ea,sg2);
 Cx d(C,si),f(E,ti),m=cr(a)+d*b,n=cr(c)+f*e;
 Cx lam(-sm(U-sq(ca),2)*a-(sm(sq(ca),2)-U)*ra/ca,
        sm(si/ca*((U-sm(sq(ca),2))*a+sm(ca*ra,2)),-sg1));
 Cx lv(-sm(U-sq(ea),2)*c-sm((sm(sq(ea),2)-U)*rc/ea,sgMean),
        sm(ti/ea*((U-sm(sq(ea),2))*c+sm(ea*rc,2*sgMean)),-sg2));
 I negR(-S,-fd(i128(18)*S,25));
 if(!inter(lam.r,negR)||!inter(lam.i,sg1>0?I(-S,0):I(0,S)))return 4;
 if(!inter(lv.r,sm(negR,sgMean))||!inter(lv.i,sg2*sgMean>0?I(-S,0):I(0,S)))return 4;
 if(!clip(lam)||!clip(lv))return 4;
 Cx k=lam*cj(lv);
 if(!clip(k))return 4;
 if(!inter(k.r,sgMean>0?I(0,S):I(-S,0)))return 4;
 if(sg1!=sg2&&!inter(k.i,sg1*sgMean>0?I(0,S):I(-S,0)))return 4;
 I xr=principalRootRe(k.r),half(-S/2,-S/2),wim=root(I(3*S/4,3*S/4));Cx w(half,wim),w2(half,-wim),one(U,Z);
 Shape sh{a,b,c,e,t,ss,v,u,C,E,d,f,lam,m,n,{Z,Z},{Z,Z}};
 i64 width=0;for(I z:box)width=std::max(width,z.r-z.l);
 int dep=0;i64 ar=xr.r-xr.l;while(ar>width/4&&dep<10){ar=(ar+1)/2;dep++;}
 for(int sign:{-1,1}){
   if(sign>0&&k.i.r<0)continue;
   if(sign<0&&k.i.l>0)continue;
   for(Cx rot:{one,w,w2})if(arcPossible(sh,xr,sign,rot,0,dep))return -1;
 }
 return 13;
}
struct Node{Box b;int depth;};
int main(int argc,char** argv){
 assert(argc==7); int sign1=std::atoi(argv[1]),sign2=std::atoi(argv[2]),signT=std::atoi(argv[3]),signH=std::atoi(argv[4]),maxD=std::atoi(argv[5]); unsigned long long cap=std::strtoull(argv[6],nullptr,10);
 std::vector<Node> stack; stack.push_back({{I(S/1001,cd(i128(16)*S,65)),N,I(S/1001,cd(i128(16)*S,65)),N},0});
 unsigned long long count=0,unresolved=0;int depmax=0; std::array<unsigned long long,14> reasons{};
 while(!stack.empty()){
   Node nd=stack.back();stack.pop_back(); count++;
   int why=prune(nd.b,sign1,sign2,signT,signH);
   if(why>=0){reasons[why]++;continue;}
   if(nd.depth>=maxD){unresolved++; std::cout<<"unresolved";for(auto a:nd.b)std::cout<<" ["<<(double)a.l/S<<","<<(double)a.r/S<<"]";std::cout<<"\n";if(unresolved>=5)break;continue;}
   int i=0; for(int j=1;j<4;j++)if(nd.b[j].r-nd.b[j].l>nd.b[i].r-nd.b[i].l)i=j; i64 l=nd.b[i].l,r=nd.b[i].r,m=narrow(i128(l)+r)/2;
   assert(l<m&&m<r); Node a=nd,b=nd;a.b[i].r=m;b.b[i].l=m;a.depth++;b.depth++;
   stack.push_back(b);stack.push_back(a);depmax=std::max(depmax,a.depth);
   if(count>=cap)break;
   if(count%1000000==0)std::cerr<<"progress "<<count<<" remaining "<<stack.size()<<" depth "<<depmax<<"\n";
 }
 std::cout<<"branch "<<sign1<<" "<<sign2<<" "<<signT<<" "<<signH<<" nodes "<<count<<" depth "<<depmax<<" unresolved "<<unresolved<<" stack "<<stack.size()<<" leaves";
 for(auto r:reasons)std::cout<<" "<<r;std::cout<<"\n";
 if(unresolved||!stack.empty())return 1;
 unsigned long long leaves=0; for(auto r:reasons)leaves+=r; assert(2*leaves==count+1);
 return 0;
}
