// Exact integer replay for MUB mean-cubic third-phase separation (§15).
// All arithmetic comparisons are BigInt; grids are controls, not analytic proof.
"use strict";
const assert=(p,m)=>{if(!p)throw Error(m)};
const abs=x=>x<0n?-x:x;
const max=(x,y)=>x>y?x:y;
let sbTested=0n,sbFeasible=0n,sbMin=1000000n,sbArg=null;
for(let k=267n;k<=800n;k++) for(let l=1n;l<=1600n;l++){
  ++sbTested;
  if((3200n-3n*k-l)**2n>4n*l*(3n*k-800n))continue;
  ++sbFeasible;
  // x/y residuals in units of 1/400, L=l/100 and K=k/100.
  const r=max(abs(6n*l+9n*k-9600n),3n*k);
  assert(4n*r>3900n,"SB rational gap failed");
  if(r<sbMin){sbMin=r;sbArg=[l,k]}
}
let bbTested=0n,bbFeasible=0n,bbExpected=0n;
function checkBB(P,k,N,D){
  ++bbTested;
  if(D<0n){D=-D;N=-N}
  if(N<=0n||N>16n*D)return;
  // L=N/D, K=k/100 and p=P/100. Require b²,e²≥0 exactly.
  if(2400n*D-3n*N*(100n-P)<0n||240000n-3n*k*P<0n)return;
  ++bbFeasible;
  assert(P===50n && k===1600n && N===16n*D,"BB classification failed");
  ++bbExpected;
  const rx=3n*N*(4n*P-100n),rxd=400n*D;
  const ry=3n*k*(300n-4n*P),ryd=40000n;
  assert(rx===12n*rxd && ry===12n*ryd,"BB residual equality failed");
}
for(let P=0n;P<=100n;P++) for(let k=1n;k<=1600n;k++){
  if(P===75n){
    // At p=3/4 the L coefficient is zero; K must be 16.
    if(k===1600n)for(let l=1n;l<=1600n;l++)checkBB(P,k,l,100n);
  } else {
    // L(3−4p)+K(4p−1)=32.
    const N=320000n-k*(4n*P-100n),D=100n*(300n-4n*P);
    checkBB(P,k,N,D);
  }
}
assert(sbFeasible===547970n,"Unexpected SB grid count");
assert(bbFeasible===1n&&bbExpected===1n,"Unexpected BB grid count");
console.log(JSON.stringify({sbTested,sbFeasible,sbMinInUnitsOf1Over400:sbMin,sbArgInHundredths:sbArg,bbTested,bbFeasible,bbExpected},(_,v)=>typeof v==="bigint"?String(v):v));
