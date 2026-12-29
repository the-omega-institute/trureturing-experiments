// Exact rational controls for universal reciprocal planar residual atom arity.
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b===0n?abs(a):gcd(b,a%b);
const F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error("den");if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]};
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>F(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]);
const cmp=(a,b)=>{let z=a[0]*b[1]-b[0]*a[1];return z>0n?1:z<0n?-1:0},eq=(a,b)=>cmp(a,b)===0,zero=F(0),one=F(1);
const scale=(a,u)=>u.map(x=>mul(a,x)),vadd=(u,v)=>u.map((x,i)=>add(x,v[i])),vsub=(u,v)=>u.map((x,i)=>sub(x,v[i])),dot=(u,v)=>add(mul(u[0],v[0]),mul(u[1],v[1])),det=(u,v)=>sub(mul(u[0],v[1]),mul(u[1],v[0]));
const same=(u,v)=>u.every((x,i)=>eq(x,v[i]));
const assert=(x,m)=>{if(!x)throw Error(m)};
let radialMiddle=0,affineProjections=0,affineRadialReject=0,affineRadialCompatible=0,determinantChecks=0,monotonePanels=0,monotoneValid=0,highOppositeChecks=0,equalGaugeChecks=0;
for(let a=-4;a<=4;a++)for(let b=-4;b<=4;b++)if(a||b)for(let k=1;k<=5;k++)for(let j=1;j<7;j++){
 const y=[F(a),F(b)],d=scale(F(k,3),[F(-b),F(a)]),l=F(j,7),x=vsub(y,scale(l,d)),z=vadd(y,scale(sub(one,l),d));
 assert(same(y,vadd(scale(sub(one,l),x),scale(l,z))),"strict middle");
 const g=dot(y,y);assert(eq(dot(y,x),g)&&eq(dot(y,z),g),"two radial equalities");
 assert(cmp(dot(x,z),g)<0,"outer dot smaller");radialMiddle++
}
for(let a=-2;a<=2;a++)for(let b=-2;b<=2;b++)for(let c=-2;c<=2;c++)for(let d=-2;d<=2;d++){
 const u=[F(a),F(b)],v=[F(c),F(d)],D=det(u,v);if(eq(D,zero))continue;
 for(let n=1;n<=10;n++){
  const t=F(n,11),h1=F(1),h2=F(2),hh=[F(3),F(4+n%3),F(7+n%5)];
  if(cmp(hh[1],hh[2])>=0)continue;
  const proj=h=>[sub(mul(div(t,h1),h),one),sub(mul(div(t,h2),h),one)];
  const solve=([p,q])=>[div(sub(mul(p,v[1]),mul(u[1],q)),D),div(sub(mul(u[0],q),mul(p,v[0])),D)];
  const [x,y,z]=hh.map(h=>solve(proj(h))),l=div(sub(hh[1],hh[0]),sub(hh[2],hh[0]));
  assert(!same(x,y)&&!same(y,z),"affine injection");
  assert(same(y,vadd(scale(sub(one,l),x),scale(l,z))),"actual projection affine");
  affineProjections++;
  const g=dot(y,y);if(cmp(dot(y,x),g)>0||cmp(dot(y,z),g)>0){affineRadialReject++;continue}
  affineRadialCompatible++;assert(eq(dot(y,x),g)&&eq(dot(y,z),g)&&cmp(dot(x,z),g)<0,"radial-compatible affine contradiction");
  const Cxy=add(one,dot(x,y)),Cyz=add(one,dot(y,z)),Cxz=add(one,dot(x,z));
  assert(!eq(mul(t,Cxz),mul(Cxy,Cyz)),"ordered true triangle impossible")
 }
 // equal gauge projections for another actual label uniquely solve same coordinates
 const p=F(a+2*b),q=F(c-3*d),x=[div(sub(mul(p,v[1]),mul(u[1],q)),D),div(sub(mul(u[0],q),mul(p,v[0])),D)];
 assert(eq(dot(u,x),p)&&eq(dot(v,x),q),"two projection identity");equalGaugeChecks++;
}
for(let p=1;p<=9;p++)for(let a=1;a<=6;a++)for(let b=a+1;b<=7;b++)for(let c=b+1;c<=8;c++)for(let d=c+1;d<=9;d++){
 const t=F(p,10),A=F(a),B=F(b),C=F(c),D=F(d);
 const G=(u,v)=>sub(div(mul(t,v),u),one);
 const cross=sub(mul(G(A,C),G(B,D)),mul(G(A,D),G(B,C)));
 const rhs=mul(mul(t,sub(div(one,A),div(one,B))),sub(D,C));
 assert(eq(cross,rhs)&&cmp(cross,zero)>0,"strict ordered cross determinant");determinantChecks++
}
const dir=r=>{let rr=mul(r,r),den=add(one,rr);return[div(sub(one,rr),den),div(mul(F(2),r),den)]};
const rays=[F(1,10),F(1,5),F(1,3),F(1,2),F(2,3),F(1),F(3,2),F(2),F(3),F(5)];
for(let i=0;i<rays.length;i++)for(let j=i+1;j<rays.length;j++)for(let a=1;a<=8;a++)for(let b=1;b<=8;b++){
 const u=[one,zero],v=scale(F(a,4),dir(rays[i])),w=scale(F(b,4),dir(rays[j]));monotonePanels++;
 if(cmp(dot(v,w),dot(v,v))>0||cmp(dot(v,w),dot(w,w))>0)continue;
 monotoneValid++;assert(cmp(dot(u,v),dot(u,w))>0,"same-side monotonic dot under both radial supports")
}
for(let p=1;p<=9;p++)for(let a=1;a<=15;a++)for(let b=1;b<=15;b++)for(let r of rays){
 const t=F(p,10),delta=sub(one,t),g=mul(F(a,10),F(b,10)),cos=dir(r)[0],x=mul(g,abs(cos[0])===cos[0]?cos:neg(cos)); // positive absolute dot from two magnitudes
 if(eq(x,zero))continue;
 const xp=div(mul(mul(delta,delta),mul(cos,cos)),x);
 assert(!(cmp(add(one,x),div(one,t))>=0&&cmp(add(one,xp),div(one,t))>=0),"opposite positive pairs not both high");highOppositeChecks++
}
console.log(JSON.stringify({radialMiddle,affineProjections,affineRadialReject,affineRadialCompatible,determinantChecks,monotonePanels,monotoneValid,highOppositeChecks,equalGaugeChecks}));
