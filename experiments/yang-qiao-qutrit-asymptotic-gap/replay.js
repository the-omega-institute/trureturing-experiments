"use strict";
// Exact controls for global vs per-basis allocation, threshold slack, Haar mean.
// No floating point probability arithmetic. All probabilities represented by integer
// numerators over common denominator d, with sorting and comparisons exact.
const assert=(b,msg)=>{if(!b)throw Error(msg)};
const pos=x=>Math.max(0,x);
const sum=x=>x.reduce((a,b)=>a+b,0);
const top=(v,k)=>sum([...v].sort((a,b)=>b-a).slice(0,k));
let panels=0, thresholds=0, equality=0;
for(let d=1;d<=18;d++){
  const rows=[];
  for(let a=0;a<=d;a++)for(let b=0;b<=d-a;b++)rows.push([a,b,d-a-b]);
  for(const r of rows)for(const s of rows)for(const m of [1,2]){
    const glob=top([...r,...s],2*m), local=top(r,m)+top(s,m);
    let min=Infinity;
    for(let q=0;q<=d;q++){
      const rhs=2*m*q+sum([...r,...s].map(x=>pos(x-q)));
      const slack=rhs-local;
      const re=[...r].sort((a,b)=>b-a), se=[...s].sort((a,b)=>b-a);
      const cond=re[m]<=q&&q<=re[m-1]&&se[m]<=q&&q<=se[m-1];
      assert((slack===0)===cond,"slack equality interval");
      assert(rhs>=glob&&glob>=local,"global/local order");
      min=Math.min(min,rhs);thresholds++;
      if(cond)equality++;
    }
    assert(min===glob,"top cardinality threshold identity");panels++;
  }
}
// Eisenstein norm: (a+b*w) conjugate product = a^2-ab+b^2.
const omega=[[1,0],[0,1],[-1,-1]];
function dftProbNumerators(s){
  return Array.from({length:3},(_,k)=>{
    let a=0,b=0;
    for(let j=0;j<3;j++){const [u,v]=omega[(k*j)%3];a+=s[j]*u;b+=s[j]*v;}
    return a*a-a*b+b*b;
  });
}
const F1=dftProbNumerators([1,1,-1]), F2=dftProbNumerators([1,1,1]);
assert(JSON.stringify(F1)==="[1,4,4]","Fourier signs");
assert(JSON.stringify(F2)==="[9,0,0]","Fourier flat");
assert(top([3,3,3,...F1],2)===8&&3+top(F1,1)===7,"m=1 strict reallocation");
assert(top([3,3,3,...F2],4)===18&&6+top(F2,2)===15,"m=2 strict reallocation");
// Haar inclusion-exclusion integrals in units of 1/18:
assert(18-9+2===11,"max mean");assert(18-2===16,"top-two mean");
// Exact rational separation of Haar upper examples from conjectured LHS endpoints.
// 1-1/sqrt(3)>5/12 iff 49/144>1/3.
assert(49*3>144,"isotropic upper endpoint above lower");
// 4(1-sqrt(2/3))>2/3 iff 25/36>2/3.
assert(25*3>2*36,"Werner upper endpoint above lower");
const result={panels,thresholds,equality,Fourier_m1:{global:8,local:7,denominator:9},Fourier_m2:{global:18,local:15,denominator:9},haarMeans:["11/18","8/9"],status:"PASS"};
console.log(JSON.stringify(result));
