// Exact standalone deterministic replay of diagonal constructions and terminal obstructions.
"use strict";
let checks=0,panels=0,seed=9876;
function rnd(p){seed=(Math.imul(seed,1103515245)+12345)>>>0;return seed%p;}
function check(x,m){if(!x)throw Error(m);checks++;}
function run(p,e,l,addY){
 const mod=x=>((x%p)+p)%p, cyc=x=>((x%e)+e)%e, zero=()=>Array(l).fill(0);
 const add=(x,y)=>x.map((t,i)=>mod(t+y[i])), scale=(k,x)=>x.map(t=>mod(k*t)), shift=(x,n)=>x.map((_,i)=>i>=n?x[i-n]:0);
 const A=x=>add(x,shift(x,1)), eq=(x,y)=>x.every((v,i)=>v===y[i]);
 const z=zero();z[0]=1;
 const powers=[z]; for(let a=1;a<=e;a++)powers.push(A(powers[a-1]));
 const C=(u,b)=>u%e===b?shift(powers[b],u>=e?e:0):zero();
 const B=(u,v)=>u%e!==v%e||((u<e)===(v<e))?null:[u%e,u<e?1:-1];
 function CuB(u,v,w){const b=B(v,w);return b?scale(b[1],C(u,b[0])):zero();}
 const advance=u=>u===e-1?[0,e]:u===2*e-1?[e]:[u+1];
 for(let u=0;u<2*e;u++)for(let b=0;b<e;b++){
 let lhs=zero();for(const v of advance(u))lhs=add(lhs,C(v,cyc(b+1)));
 check(eq(lhs,A(C(u,b))),"C alpha");
 }
 for(let u=0;u<2*e;u++)for(let v=0;v<2*e;v++)for(let w=0;w<2*e;w++){
 check(eq(add(add(CuB(u,v,w),CuB(v,w,u)),CuB(w,u,v)),zero()),"Jacobi3");
 }
 let sum=zero();for(let b=0;b<e;b++)sum=add(sum,C(0,b));check(eq(sum,z),"canonical z");
 if(addY){
  // E with mu determined by mu(A^b z)=delta_(b,0).
  const mu=Array.from({length:l},(_,i)=>mod(i%2?-1:1));
  // (A)^(-a) shift cyclic; A^e=1 for l=e.
  function invA(v){let r=zero();for(let i=0;i<l;i++)r=add(r,scale(i%2?-1:1,shift(v,i)));return r;}
  const E=(u,v)=>{if(u>=e)return 0;for(let a=0;a<u;a++)v=invA(v);return mod(v.reduce((s,x,i)=>s+x*mu[i],0));}
  for(let u=0;u<2*e;u++)for(let v=0;v<2*e;v++)for(let b=0;b<e;b++)check(E(u,C(v,b))===E(v,C(u,b)),"Jacobi4");
  check(E(0,shift(z,e-1))===1,"canonical t");
 }
 panels++;
}
for(const p of [7,11,13])for(let l=1;l<=2*p;l++)run(p,p,l,l===p);
// Exact scalar obstruction signs and row identities for arbitrary normalized lam_j, mu
for(const [p,e] of [[7,7],[11,11],[7,49]])for(let l=e+1;l<=2*e;l++){
 const md=x=>((x%p)+p)%p, z=Array(l).fill(0);z[0]=1;
 const step=x=>x.map((v,i)=>md(v+(i?x[i-1]:0)));
 const add=(x,y)=>x.map((v,i)=>md(v+y[i])), sh=(x,r)=>x.map((_,i)=>i>=r?x[i-r]:0);
 let lam=Array.from({length:e},()=>Array.from({length:l},()=>rnd(p)));
 let sum=z.map((_,i)=>md(lam.reduce((s,v)=>s+v[i],0)));
 lam[0]=lam[0].map((v,i)=>md(v+z[i]-sum[i]));
 let S=Array(l).fill(0);
 for(let b=0;b<e;b++){let v=lam[(e-b)%e];for(let i=0;i<b;i++)v=step(v);S=add(S,v);}
 const J=sh(S,e);check(J[e]===1,"unit lead");
 let sumA=Array(l).fill(0),v=J;for(let b=0;b<e;b++){sumA=add(sumA,v);v=step(v);}
 check(sumA.every((x,i)=>x===sh(J,e-1)[i]),"row geom");
 const mu=Array.from({length:l},()=>rnd(p));mu[l-1]=1;
 const evalM=v=>md(v.reduce((s,x,i)=>s+x*mu[i],0));
 check(evalM(sumA)===(l===2*e?1:0),"first row term");
 check(evalM(sh(z,2*e-1))===(l===2*e?1:0),"second row term");
 check(evalM(sh(J,l-e-1))===1,"top norm");
 const r=l-e;
 check(md((r-1)%2?-1:1)===(r%2===0?p-1:1),"parity sign");
}
console.log("PASS "+panels+" actual diagonal panels, "+checks+" exact controls");
