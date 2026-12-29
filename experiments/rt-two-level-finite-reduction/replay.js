"use strict"; const assert=require("node:assert/strict");
let n=0;
const gt=(an,ad,bn,bd)=>BigInt(an)*BigInt(bd)>BigInt(bn)*BigInt(ad);
assert(gt(1,10,5*49,3*3072)); // 1/64+1/3072=49/3072
assert(gt(9,10,5,96));
assert(50>49); // (5 sqrt2)^2>7²
for(let j=1;j<=1000;j++){
  const en=BigInt(j), ed=1500n; // epsilon<=2/3
  const m=(128n*ed+en-1n)/en; // weaker pi>2 lower bound
  assert((m-1n)*en>64n*ed);
  // gamma²/2 <= epsilon/3072
  assert(en*3072n<=2048n*ed);
  // positive endpoint normalized product lower
  assert(5n*(49n)*10n < 3n*3072n);
  n++;
}
// c rational in (0,1/2), exact duplicate curve comparisons
let copies=0;for(let d=2;d<=150;d++) for(let p=1;2*p<d;p++){
 let P=BigInt(p),D=BigInt(d);
 // ratio high/low=((1-2c²)(1+c))/(1-c) > 1.
 assert((D*D-2n*P*P)*(D+P)>D*D*(D-P));
 // recompute both duplicate curves from Cauchy exact a=1/(1-2c²)
 const an=D*D,ad=D*D-2n*P*P;
 const ln=2n*P,ld=D+P, hn=2n*P*(D+P)*ad,hd=D*D*ad+an*P*P;
 // t(1+delta*r²)=(1-delta*sqrt(a*r²)*c)^2
 for(const high of [false,true]){
 const u=high?hn:ln,v=high?hd:ld, rn=high?an:ad,rd=high?ad:an;
 const gn=high?an*P:P,gd=high?ad*D:D;
 assert((v-u)*(v*rd+u*rn)*gd*gd===(v*gd-u*gn)**2n*rd);
 }
 copies++;
}
console.log("PASS",n,copies);
