// Exact modular certificate for the p=2621 unresolved rational-center valuation case.
"use strict";
const p=2621n,N=2620,m=p**3n;
const md=(x,n)=>(x%n+n)%n;
const ck=(b,s)=>{if(!b)throw Error(s);};
for(let d=2n;d*d<=p;d++)ck(p%d!==0n,"prime");
const T=[[0n,1n,1n]];
let a=0n,b=1n,c=1n, first=0, samples=[0n];
for(let t=1;t<=2*N;t++){
 [a,b,c]=[b,c,md(a+b+c,m)];
 if(t%N===0)samples.push(a);
 if(!first&&a%p===0n&&b%p===1n&&c%p===1n)first=t;
}
ck(first===N,"least period");
const d1=md(samples[1]-samples[0],m),d2=md(samples[2]-2n*samples[1]+samples[0],m);
ck(d1%p**2n===0n&&d2%p**2n===0n,"second divisibility");
ck(d1/p**2n===431n&&d2/p**2n===1446n,"normalized quadratic");
const P=z=>md(431n*z+723n*z*(z-1n),p),der=z=>md(431n+723n*(2n*z-1n),p);
const z=2016n,u=md(BigInt(N)*z,p);
ck(P(z)===0n&&der(z)!==0n&&z!==0n,"simple nonzero root");
ck(u===605n,"index residue");
for(const [r,s]of [[0n,1n],[-1n,1n],[-4n,1n],[-17n,1n],[1n,3n],[-5n,3n]])ck(md(s*u-r,p)!==0n,"exclude twisted rational zero");
console.log("PASS p=2621 N=2620, samples",samples.map(String).join(","),"delta1",String(d1),"delta2",String(d2),"root2016 derivative",String(der(z)),"index605");
