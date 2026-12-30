// Exact (BigInt only) replay of the five-cycle Laurent/Floquet rational-ray reconstruction.
// All panel phases are rational in Q(sqrt(-D)); the actual nonnegative column rays
// are integer but arbitrary positive diagonal weights need not have rational square roots.
"use strict";
const N=5, mod=x=>(x+N)%N, ar=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const assert=(b,m)=>{if(!b)throw Error(m)};
let ctr={panels:0,noAliasTerms:0,laurentCoefficients:0,kernelColumns:0,rayCoordinates:0};
function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));}
const PM={};for(let n of [4,5]) PM[n]=perms(ar(n,i=>i)).map(p=>[p,(-1n)**BigInt(p.reduce((s,x,i)=>s+p.slice(i+1).filter(y=>y<x).length,0))]);
const rep=(x)=>{let s=mod(x);return s>2?s-5:s};
const exponent=(i,j)=>{let s=rep(i-j);return (i-j-s)/5};
const Z=[0n,0n],O=[1n,0n], plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[0],-a[1]], sc=(a,k)=>[a[0]*k,a[1]*k], cj=a=>[a[0],-a[1]], eq=(a,b)=>a[0]===b[0]&&a[1]===b[1], non=a=>!eq(a,Z);
function detLaur(M, ex){
 let out=new Map();
 for(const [p,sg] of PM[5]){
  let c=sg,e=0;for(let i=0;i<5;i++){c*=M[i][p[i]];e+=ex(i,p[i]);}
  out.set(e,(out.get(e)||0n)+c);
 } return out;
}
function polyMul(a,b){let r=new Map();for(let [i,x] of a)for(let[j,y]of b)r.set(i+j,(r.get(i+j)||0n)+x*y);return r;}
function panel(D, p, q, R, W){
 const mul=(a,b)=>[a[0]*b[0]-D*a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
 const dot=(a,b)=>a.reduce((v,x,i)=>plus(v,mul(x,b[i])),Z);
 const detK=M=>PM[M.length].reduce((v,[p,s])=>plus(v,sc(p.reduce((x,j,i)=>mul(x,M[i][j]),O),s)),Z);
 const h=p.map((x,i)=>q[i]*q[i]+D*x*x);
 const c=p.map((x,i)=>q[i]*q[i]-D*x*x), u=p.map((x,i)=>2n*x*q[i]);
 const H=h.reduce((a,b)=>a*b,1n);
 // angle sum < pi from 2 atan(t sqrt D) <= 2t sqrt D: each t sqrt D < 1/5.
 p.forEach((x,i)=>assert(25n*D*x*x<q[i]*q[i],"angular panel"));
 const G=ar(5,i=>ar(5,j=>{
  let s=rep(i-j),k=mod(j-1);
  if(s===-1)return R[i]*(H/h[j])*u[j];
  if(s===1)return R[i]*(H/h[k])*u[k];
  if(s===0)return R[i]*(H/(h[k]*h[j]))*(u[k]*c[j]+c[k]*u[j]);
  return 0n;
 }));
 const A=ar(5,i=>ar(5,k=>ar(5,j=>G[i][j]*W[j]*G[k][j]).reduce((a,b)=>a+b,0n)));
 for(let i=0;i<5;i++)for(let k=0;k<5;k++)for(let j=0;j<5;j++)if(G[i][j]*G[k][j]!==0n){
  assert(exponent(i,j)-exponent(k,j)===exponent(i,k),"winding alias");ctr.noAliasTerms++;
 }
 const g=detLaur(G,exponent), a=detLaur(A,exponent), P=g.get(1);
 assert(P>0n&&P===g.get(-1),"balanced upper/lower product");
 for(let [i,x] of g)if(Math.abs(i)>1)assert(x===0n,"degree");
 const C=g.get(0), detW=W.reduce((a,b)=>a*b,1n), sq=polyMul(g,g);
 for(let k=-5;k<=5;k++){
  assert((a.get(k)||0n)===detW*(sq.get(k)||0n),"det Laurent identity");ctr.laurentCoefficients++;
 }
 assert(a.get(2)===detW*P*P&&a.get(1)===2n*detW*P*C,"rational c extract");
 const z=neg(c.reduce((a,x,i)=>mul(a,[x,u[i]]),O)); // z = numerator / H
 assert(z[1]!==0n&&z[0]*z[0]+D*z[1]*z[1]===H*H,"nonreal unit multiplier");
 assert(2n*P*z[0]+C*H===0n,"actual det root");
 assert((C+2n*P)!==0n,"untwisted invertible");
 // M = H*A(z): integer coordinates in Q(sqrt(-D)).
 const zp=e=>e===1?z:e===-1?cj(z):[H,0n];
 const M=ar(5,i=>ar(5,j=>sc(zp(exponent(i,j)),A[i][j])));
 assert(eq(detK(M),Z),"singular twisted Gram");
 let w;for(let j=0;j<5;j++){
  const col=ar(5,i=>sc(detK(M.filter((_,r)=>r!==j).map(row=>row.filter((_,r)=>r!==i))),(-1n)**BigInt(i+j)));
  if(col.some(non)){w=col;break;}
 }
 assert(!!w&&w.every(non),"rank four and all kernel coordinates nonzero");
 M.forEach(row=>assert(eq(dot(row,w),Z),"exact cofactor kernel"));
 for(let j=0;j<5;j++){
  const ids=[mod(j-1),j,mod(j+1)];
  // B(z)^* coefficient at row j is G_ij times z^(-exponent(i,j)).
  const coeff=ids.map(i=>mul(zp(-exponent(i,j)),w[i]));
  assert(eq(coeff.reduce((a,x,k)=>plus(a,sc(x,G[ids[k]][j])),Z),Z),"literal column annihilation");
  const [a,b,d]=coeff, cr=[b[0]*d[1]-b[1]*d[0],d[0]*a[1]-d[1]*a[0],a[0]*b[1]-a[1]*b[0]];
  assert(cr.every(x=>x!==0n),"rational one-dimensional real kernel");
  for(let k=0;k<3;k++){
   assert(cr[k]*G[ids[0]][j]===cr[0]*G[ids[k]][j],"exact rational ray recovery");ctr.rayCoordinates++;
  }
  // Recover column weight from unique distance-two entry (cross multiplication).
  assert(A[ids[0]][ids[2]]===G[ids[0]][j]*W[j]*G[ids[2]][j],"unique ray weight");
  ctr.kernelColumns++;
 }
 ctr.panels++;
}
for(let D of [1n,2n,3n,5n,7n])for(let n=0;n<12;n++){
 let p=ar(5,i=>BigInt(1+(n*3+i*7)%4)),q=ar(5,i=>BigInt(70+(n*5+i*3)%13)),
 R=ar(5,i=>BigInt(1+(n*7+i*3)%5)),W=ar(5,i=>BigInt(1+(n*11+i*5)%17));
 panel(D,p,q,R,W);
}
// Eriksson Remark 4.2 exact rational weighted unrestricted factor:
// in edge-generator coordinates p_i=e_i+e_{i+1}, diagonal 3, neighbors 1;
// use all p_i weight1 and all (p_i+p_{i+1}) weight1.
const edge=ar(5,i=>ar(5,j=>BigInt(j===i||j===mod(i+1))));
const terms=[...edge,...edge.map((r,i)=>r.map((x,j)=>x+edge[mod(i+1)][j]))];
const H=ar(5,i=>ar(5,j=>BigInt(i===j?8:Math.abs(rep(i-j))===1?5:1)));
const hGram=ar(5,i=>ar(5,j=>terms.reduce((s,r)=>s+r[i]*r[j],0n)));
assert(hGram.every((r,i)=>r.every((x,j)=>x===H[i][j])),"Horn rational factor");
const horn=ar(5,i=>ar(5,j=>BigInt(Math.abs(rep(i-j))===1?-1:1)));
assert(H.reduce((s,r,i)=>s+r.reduce((u,x,j)=>u+x*horn[i][j],0n),0n)===0n,"Horn exposure");
assert(detLaur(H,()=>0).get(0)>0n,"Horn full determinant");
console.log(JSON.stringify({...ctr,hornExact:true}));
