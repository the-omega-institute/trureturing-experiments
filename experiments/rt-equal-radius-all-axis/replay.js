const assert=require('node:assert/strict');
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function Q(a,b=1){a=BigInt(a);b=BigInt(b);assert(b!==0n);if(b<0n){a=-a;b=-b;}let d=gcd(a,b);return [a/d,b/d];}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]), div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]), sq=a=>mul(a,a), cmp=(a,b)=>{const d=a[0]*b[1]-b[0]*a[1];return d<0n?-1:d>0n?1:0;}, eq=(a,b)=>assert.deepEqual(a,b), q=Q;
const one=q(1),two=q(2),zero=q(0),three=q(3),four=q(4);
function EO(t,u,v){
 const E=sub(mul(sq(t),mul(sub(mul(sq(u),v),one),sub(v,one))),sq(sub(mul(mul(t,u),add(one,v)),two)));
 const O=sub(mul(sub(sub(two,t),mul(mul(t,sq(u)),v)),sub(sub(two,t),mul(t,v))),mul(mul(sq(t),sq(u)),sq(sub(one,v))));
 return [E,O];
}
let identities=0,reduced=0,monotone=0,regular=0,maxChecks=0;
for(let d=2;d<=21;d++)for(let n=1;n<d;n++){
 const t=q(n,d),A=mul(t,sub(mul(three,t),one)),B=add(sub(mul(q(6),sq(t)),mul(four,t)),two),D=mul(mul(four,t),sub(one,t));
 const P=x=>sub(add(mul(A,sq(x)),mul(B,x)),D);
 for(let j=1;j<=20;j++){
  const x=q(j,11),u=add(one,x),v=q(j+1,7),[E,O]=EO(t,u,v);
  eq(add(E,O),mul(mul(mul(q(-2),t),x),sub(add(mul(t,add(u,one)),mul(x,v)),two)));identities++;
  const vv=sub(div(mul(two,sub(one,t)),x),t),[EE,OO]=EO(t,u,vv);
  eq(add(EE,OO),zero);
  eq(mul(x,EE),mul(sub(add(mul(t,x),mul(two,t)),two),P(x)));reduced++;
  for(let k=j+1;k<=21;k++){
   const y=q(k,11);assert(cmp(y,two)<0);
   const slope=add(B,mul(A,add(x,y)));
   assert(cmp(slope,one)>=0);assert(cmp(P(y),P(x))>0);
   eq(sub(P(y),P(x)),mul(sub(y,x),slope));monotone++;
  }
 }
}
for(let m=3;m<=200;m++)for(let l=1;2*l<m;l++){
 const n=2*m,mod=x=>(x%n+n)%n,actual=new Set();
 for(let i=0;i<n;i++){
  const x=mod(i+m-l),y=mod(i+1+m+l);
  assert(new Set([i,(i+1)%n,x,y]).size===4||2*l+1>=m);
  if(2*l+1>=m)continue; // positive-balance gap condition (2l+1)γ<π
  actual.add(x);
 }
 if(2*l+1>=m)continue;regular++;
 assert.equal(actual.size,n);
 for(let maximum=0;maximum<n;maximum++){
  const i=mod(maximum-m+l);
  assert.equal(mod(i+m-l),maximum);assert(maximum!==i&&maximum!==mod(i+1));maxChecks++;
 }
}
// Exact NONVACUOUS equal-norm strict four-ray contact, t=1/3.
// normalized vector (x, sqrt(5)y)/27; actual feature scale sqrt(2/3).
const t=q(1,3),delta=q(2,3),U=q(5,3),V=q(5,3),D=[[27,0],[-18,9],[-3,-12],[22,7]],z=[3,7,7,3];
const h=[one,U,mul(U,V),mul(mul(U,V),U)];
const dot=(a,b)=>mul(delta,q(a[0]*b[0]+5*a[1]*b[1],729));
let floors=0,gauges=0;
for(let i=0;i<4;i++){eq(dot(D[i],D[i]),delta);for(let j=i+1;j<4;j++){eq(add(one,dot(D[i],D[j])),mul(t,div(h[j],h[i])));gauges++;}}
const full=D.concat(D.map(a=>a.map(x=>-x)));
for(const a of full)for(const b of full){assert(cmp(add(one,dot(a,b)),t)>=0);floors++;}
for(let coord=0;coord<2;coord++)assert.equal(D.reduce((s,a,i)=>s+a[coord]*z[i],0),0);
const [E,O]=EO(t,U,V);eq(E,zero);eq(O,zero);
// Rational dot comparisons in the symmetry implication: for cos s>cos r,
// gain ratio U_s/U_r<1, while positive cross differences have larger
// cosine-difference numerator by elementary angle reflection. This exact
// control checks the ratio sign on positive rational samples.
let ratioChecks=0;
for(let a=1;a<20;a++)for(let b=1;b<20;b++)if(a!==b)for(let c=1;c<15;c++){
 const cs=q(a,20),cr=q(b,20),d=q(c,15),ratio=div(sub(one,mul(d,cs)),sub(one,mul(d,cr)));
 assert.equal(cmp(ratio,one),-cmp(cs,cr));ratioChecks++;
}
console.log(JSON.stringify({identities,reduced,monotone,regular,maxChecks,gauges,floors,ratioChecks,exactContact:'t=1/3, U=V=5/3, positive balance (3,7,7,3)'}));
