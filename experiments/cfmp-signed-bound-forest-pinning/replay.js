"use strict";
const assert=(p,m)=>{if(!p)throw Error(m)};
let seed=120301,rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n);
let metric=0;
function parts(r,a,b,c,d,S){
 const den=r*r-S*S,A=S*(a*b+c*d)+r*(a*c+b*d),
 D1=S*(r*r+a*a+d*d-S*S)+2n*r*a*d,
 D2=S*(r*r+b*b+c*c-S*S)+2n*r*b*c;
 // scaled numerator A/(S*den) and normalized sqrt factors D_i/(S*den).
 return [A,D1,D2,S*den];
}
for(let i=0;i<20000;i++){
 const S=100n,vals=Array.from({length:5},()=>101n+BigInt(rand(10000))),base=parts(...vals,S);
 assert(base.every(x=>x>0n),"positive factors");
 for(let j=0;j<5;j++){
 const w=vals.slice();w[j]+=1n+BigInt(rand(1000));const p=parts(...w,S);
 for(let k=0;k<3;k++){
 let diff=p[k]*base[3]-base[k]*p[3];
 assert(j===0?diff<0n:diff>=0n,"signed factor");
 }
 // numerator strictly increases on every transverse change so upper strictly increases.
 assert(j===0||p[0]*base[3]>base[0]*p[3],"strict numerator");metric++;
 }
}
function closure(rows,n,pick){
 let bits=Array(n+1).fill(0);bits[0]=3;let count=0;
 for(;;){let E=[];
 for(let row of rows)for(let j=0;j<6;j++){
 let e=row.owner[j],need=row.mark[j]?2:1;
 if(!(bits[e]&need)&&row.owner.every((f,k)=>k===j||!!(bits[f]&(row.mark[k]?1:2))))E.push([e,need]);
 }
 if(!E.length)return {bits,count};let [e,b]=pick(E);bits[e]|=b;count++;
 }
}
let forest=0,facts=0;
for(let test=0;test<4000;test++){
 const n=2+rand(24),sel=Array(n+1).fill(0),tr=Array(n+1).fill(0),rows=[];
 function add(e,f,se,sf){let mark=[1,0,0,1,0,0],a=Array(6).fill(0);let i=se?0:1,j=sf?3:2;a[i]=e;if(f)a[j]=f;
 rows.push({owner:a,mark});(se?sel:tr)[e]++;if(f)(sf?sel:tr)[f]++}
 // Random rooted forest, at most 2 literal cells per pair and no repeated unknown.
 for(let e=2;e<=n;e++)if(rand(4)){let f=1+rand(e-1);for(let t=0,T=1+rand(2);t<T;t++)add(e,f,sel[e]<2&&rand(2),sel[f]<2&&rand(2))}
 for(let e=1;e<=n;e++){while(sel[e]<2)add(e,0,1,0);let goal=2+rand(4);while(tr[e]<goal)add(e,0,0,0);assert(sel[e]===2&&tr[e]>=2,"exact marks")}
 let a=closure(rows,n,E=>E[0]),b=closure(rows,n,E=>E.at(-1));assert(a.bits.every(x=>x===3)&&b.bits.every(x=>x===3),"forest closure");forest++;facts+=a.count;
}
// Explicit cyclic necessary-model obstruction; each owner degree6, two selected.
let cyc=0;
for(let n=3;n<=30;n++){
 let rows=[];for(let e=1;e<=n;e++){let f=e%n+1;
 for(let k=0;k<2;k++)rows.push({owner:[e,f,0,0,0,0],mark:[1,0,0,1,0,0]});
 for(let k=0;k<2;k++)rows.push({owner:[0,e,0,0,0,0],mark:[1,0,0,1,0,0]});
 }
 let v=closure(rows,n,E=>E[0]).bits;assert(v.slice(1).every(x=>x===1),"cyclic U absent");
 let e=1,prev=0;for(let k=0;k<2*n;k++){let next=e%n+1;assert(next!==prev,"nonbacktracking");prev=e;e=next;}assert(e===1,"cycle witness");cyc++;
}
console.log(JSON.stringify({status:"PASS",metric,forest,facts,cyc}));
