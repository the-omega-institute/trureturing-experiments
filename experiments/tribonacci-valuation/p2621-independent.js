// Independent exact audit and full chart replay for the p=2621 Tribonacci valuation classification.
"use strict";
const p=2621n,N=p-1n,M=p**3n;
function mod(x,m){return ((x%m)+m)%m}
function check(b,label){if(!b)throw new Error(label)}
for(let d=2n;d*d<=p;d++)check(p%d!==0n,"primality");
const I=[[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]],A=[[0n,1n,0n],[0n,0n,1n],[1n,1n,1n]];
function mul(a,b,m){return a.map(r=>b[0].map((_,j)=>r.reduce((s,x,i)=>(s+x*b[i][j])%m,0n)))}
function pow(a,n,m){let r=I;while(n){if(n&1n)r=mul(r,a,m);a=mul(a,a,m);n>>=1n}return r;}
function eye(a,m){return a.every((r,i)=>r.every((x,j)=>mod(x,m)===(i===j?1n:0n)))}
function T(n,m){let a=pow(A,n,m);return (a[0][1]+a[0][2])%m}
check(eye(pow(A,N,p),p),"period");
for(const q of [2n,5n,131n])check(!eye(pow(A,N/q,p),p),"proper divisor of period");
const d1=T(N,M),sample=T(2n*N,M),d2=mod(sample-2n*d1,M);
check(d1===2960815271n&&sample===15855131428n&&d2===9933500886n,"quadratic samples");
const z0=2016n,P=z=>mod(431n*z+723n*z*(z-1n),p),Dp=z=>mod(431n+723n*(2n*z-1n),p);
check(P(z0)===0n&&Dp(z0)===292n&&Dp(0n)!==0n&&N*z0%p===605n,"simple root and exact index");
for(const [r,s] of [[0n,1n],[-1n,1n],[-4n,1n],[-17n,1n],[1n,3n],[-5n,3n]])check(mod(s*(N*z0%p)-r,p)!==0n,"irrationality");
const seq=[0n,1n,1n];for(let n=3;n<2*Number(N)+1;n++)seq.push((seq.at(-3)+seq.at(-2)+seq.at(-1))%M);
const centers=new Map([[1745,[-5n,3n,1576n]],[1747,[1n,3n,1045n]],[2603,[-17n,1n,1823n]],[2616,[-4n,1n,728n]],[2619,[-1n,1n,364n]]]);
const observed=[];
for(let l=0;l<Number(N);l++)if(seq[l]%p===0n){
  const ds=mod(seq[l+Number(N)]-seq[l],M);
  check(ds%p===0n,"chart slope divisible");
  const slope=(ds/p)%p;
  if(l===0){check(slope===0n,"exceptional chart");observed.push(l);continue;}
  const rho=centers.get(l);check(rho!==undefined,"unexpected chart");
  const [a,b,expected]=rho;check(slope===expected&&slope!==0n,"unit slope");
  check(mod(a-b*BigInt(l),N)===0n,"rational center chart");
  // Direct check of reduced linear chart at its rational center using cross multiplication.
  check(mod(b*N*(seq[l]/p)+slope*(a-b*BigInt(l)),p)===0n,"center reduced equation");
  observed.push(l);
}
check(JSON.stringify(observed)==="[0,1745,1747,2603,2616,2619]","full chart census");
let x=z0,R=p;let inv=1499n;
check(mod(inv*292n,p)===1n,"slope inverse");
const roots=[x];
for(let k=1;k<7;k++){
 const g=T(N*x,p*p*R*p)/(p*p);
 check(g%R===0n,"known congruence");
 x+=R*mod(-inv*(g/R),p);R*=p;
 check(T(N*x,p*p*R)===0n,"certified lifted root");roots.push(x);
}
check(roots[1]===6344836n&&roots[2]===6642418042n,"second and third root digits");
console.log("PASS: matrix period, quadratic, 2620 chart census, exact 6 higher Hensel lifts",observed,roots.map(String));
