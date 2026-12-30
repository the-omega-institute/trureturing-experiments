// Exact modular p=163 full Tribonacci valuation chart certificate.
"use strict";
const p=163n,m=p*p,N=162,q=54,ck=(b,s)=>{if(!b)throw Error(s)};
for(let d=2n;d*d<=p;d++)ck(p%d!==0n,"prime");
let a=0n,b=1n,c=1n,T=[],first=0,s54;
for(let n=0;n<2*N+1;n++){
 T.push(a);if(n===q)s54=[a%p,b%p,c%p];
 if(n>0&&!first&&a%p===0n&&b%p===1n&&c%p===1n)first=n;
 [a,b,c]=[b,c,(a+b+c)%m];
}
ck(first===N,"full least period");
ck(s54.every((x,i)=>x===[0n,58n,58n][i]),"scalar reduced period");
ck(58n**3n%p===1n&&58n!==1n,"scalar order3");
let zeros=[],slopes=[];
for(let ell=0;ell<N;ell++){
 let z=T[ell]%p===0n,valid=[0,-1,-4,-17].some(a=>(ell-a)%q===0);
 ck(z===valid,"zero chart classification");
 if(z){const d=(T[ell+N]-T[ell]+m)%m;ck(d%p===0n&&d!==0n,"nonzero slope");zeros.push(ell);slopes.push(Number(d/p));}
}
ck(zeros.join()==="0,37,50,53,54,91,104,107,108,145,158,161","zero list");
ck(slopes.join()==="110,151,151,87,23,119,119,156,30,56,56,83","slope list");
console.log("PASS p163 full period 162, scalar A^54=58I, zeros",zeros.join(","),"slope",slopes.join(","));
