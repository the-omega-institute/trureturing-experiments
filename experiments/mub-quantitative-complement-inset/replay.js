// Exact rational replay for the uniform complement inset theorem.
"use strict";
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const neg=a=>Q(-a[0],a[1]), sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const lt=(a,b)=>a[0]*b[1]<b[0]*a[1],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const sq=a=>mul(a,a),cube=a=>mul(sq(a),a);
let checks=0;function check(ok,label){if(!ok)throw Error(label);checks++}
const zero=Q(0),one=Q(1),two=Q(2),three=Q(3);
const ell=Q(20000,40221),c=Q(3407,10000),b=Q(221,40221),maxb=Q(39779,40221);
check(eq(sub(div(two,mul(three,ell)),one),c),"unequal packet exact cap");
check(lt(Q(1,3),c)&&lt(c,Q(1,2)),"cap interval");
check(lt(sq(Q(22,75)),sub(Q(2,3),mul(Q(5),sq(c)))),"Welch individual lower");
check(lt(zero,sub(sub(div(one,c),two),mul(two,c))),"kernel switching margin");
check(eq(div(sub(Q(1,3),Q(22,75)),two),Q(1,50)),"prior e bound");
check(lt(Q(1,3),sq(Q(3,5))),"projector Gram inverse norm");
const f=t=>div(mul(t,sq(sub(three,t))),Q(4));
const fp=t=>div(mul(sub(three,t),sub(three,mul(three,t))),Q(4));
const g=S=>sub(f(mul(Q(10,3),S)),S);
const gp=S=>sub(mul(Q(10,3),fp(mul(Q(10,3),S))),one);
check(eq(fp(Q(1,5)),Q(42,25)),"f derivative lower endpoint");
check(eq(gp(Q(3,50)),Q(23,5)),"g derivative lower endpoint");
check(eq(f(Q(1,5)),Q(49,125)),"det upper endpoint");
check(eq(g(Q(3,50)),Q(83,250)),"real A upper endpoint");
check(lt(Q(3,1000),sub(cube(Q(47,150)),sq(Q(83,500)))),"A imaginary lower");
check(lt(Q(1,30),sub(Q(1,27),sq(Q(3,100)))),"B imaginary lower");
check(eq(mul(Q(3,1000),Q(1,30)),Q(1,10000)),"imaginary cycle product lower");
check(lt(mul(sq(Q(83,500)),sq(Q(3,100))),Q(1,10000)),"real cycle product upper");
check(eq(sub(one,mul(two,ell)),b),"complement lower inset");
check(eq(sub(one,mul(two,b)),maxb),"barycentric upper inset");
check(eq(sub(one,mul(three,b)),Q(39558,40221)),"homothety scale");
for(let i=0;i<=1000;i++){
 const t=Q(i,5000),S=Q(3*i,50000);
 check(!lt(fp(t),Q(42,25)),"derivative interval f");
 check(!lt(gp(S),Q(23,5)),"derivative interval g");
 check(!lt(g(Q(3,50)),g(S)),"g endpoint");
}
let switches=0;
for(let mask=0;mask<16;mask++){
 const z=Array.from({length:4},(_,i)=>(mask>>i&1)?Q(-1):one);
 const G=z.map((zi,i)=>z.map((zj,j)=>i===j?one:mul(Q(-1,3),mul(zi,zj))));
 G.forEach((row,i)=>{check(eq(row.reduce((s,g,j)=>add(s,mul(g,z[j])),zero),zero),"literal tetra kernel");row.forEach((g,j)=>{if(i!==j)check(eq(mul(g,mul(z[i],z[j])),Q(-1,3)),"switch tetra sign")})});
 switches++;
}
console.log(JSON.stringify({checks,switches,ellUpper:"20000/40221",allLower:"221/40221"}));
