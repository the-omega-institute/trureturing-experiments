"use strict";
const assert=(p,m)=>{if(!p)throw Error(m)};
const frame=[[0,1,2,3,4,5],[1,2,0,4,5,3],[2,1,0,5,4,3],[3,1,5,0,4,2],[4,5,0,1,2,3],[5,4,0,2,1,3]];
const N=(r,a,b,o,c,d)=>a*b+c*d+r*(a*c+b*d)-(r*r-1n)*o;
const D=(r,a,d)=>r*r+a*a+d*d+2n*r*a*d-1n;
const opp=(x,j)=>N(...frame[(j+3)%6].map(k=>x[k]));
function det(a){if(a.length===1)return a[0][0];return a[0].reduce((s,v,j)=>s+(j%2?-1n:1n)*v*det(a.slice(1).map(row=>row.filter((_,k)=>k!==j))),0n)}
let seed=13082,rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n);
let controls=0,flat=0;
for(let i=0;i<20000;i++){
 const x=Array.from({length:6},()=>2n+BigInt(rand(1000))),[r,a,b,o,c,d]=x;
 const G=[[1n,-r,-a,-b],[-r,1n,-d,-c],[-a,-d,1n,-o],[-b,-c,-o,1n]];
 const delta=-det(G);
 assert(-o*opp(x,3)-a*opp(x,1)-d*opp(x,5)===D(r,b,c)-delta,"endpoint 2 cofactor");
 assert(-o*opp(x,3)-b*opp(x,2)-c*opp(x,4)===D(r,a,d)-delta,"endpoint 3 cofactor");
 controls+=2;
}
// Exactly flat symmetric panel r=o=2a²/(a−1)+1 for a? use equilateral transverse a:
for(let h=2n;h<=1000n;h++){
 const x=[2n*h+1n,h,h,2n*h+1n,h,h];
 const [r,a,b,o,c,d]=x;
 // N²=D1D2 since r−1=2h, and upper=(2h²)/(r−1)+... selected r=o=2h+1
 assert(N(...x)===-D(r,a,d),"exact selected symmetric boundary");
 for(let j of [1,2,4,5])assert(opp(x,j)>0n,"transverse normal");
 assert(-x[3]*opp(x,3)>x[1]*opp(x,1)+x[5]*opp(x,5),"strict normalized contraction");
 flat++;
}
console.log(JSON.stringify({status:"PASS",controls,flat}));
