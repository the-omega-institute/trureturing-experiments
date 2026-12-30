// Exact BigInt Laurent-kernel interpolation for missing Hildebrand rays.
"use strict";
const N=6,mod=x=>(x%6+6)%6, ar=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const assert=(b,m)=>{if(!b)throw Error(m)};
const rep=x=>{let s=mod(x);return s>3?s-6:s}, exp=(i,j)=>(i-j-rep(i-j))/6;
const P=(x=0n,e=0)=>x?new Map([[e,x]]):new Map();
function plus(a,b,s=1n){let r=new Map(a);for(let [i,x]of b){let y=(r.get(i)||0n)+s*x;if(y)r.set(i,y);else r.delete(i);}return r;}
function scale(a,s,e=0){let r=new Map();if(s)for(let [i,x]of a)r.set(i+e,x*s);return r;}
function mul(a,b){let r=P();for(let [i,x]of a)for(let [j,y]of b)r=plus(r,P(x*y,i+j));return r;}
const zero=a=>a.size===0;
function det(M){if(!M.length)return P(1n);let r=P();for(let j=0;j<M.length;j++)r=plus(r,mul(M[0][j],det(M.slice(1).map(row=>row.filter((_,i)=>i!==j)))),(-1n)**BigInt(j));return r;}
const sub=(M,I,J)=>I.map(i=>J.map(j=>M[i][j]));
const cmul=(a,b,D)=>[a[0]*b[0]-D*a[1]*b[1],a[0]*b[1]+a[1]*b[0]], cadd=(a,b)=>[a[0]+b[0],a[1]+b[1]], cs=(a,s)=>[a[0]*s,a[1]*s];
function evalNonzero(f,z,h,D){let m=0;for(let k of f.keys())m=Math.max(m,Math.abs(k));let r=[0n,0n];for(let [k,a]of f){let w=k<0?[z[0],-z[1]]:z,v=[1n,0n];for(let j=0;j<Math.abs(k);j++)v=cmul(v,w,D);r=cadd(r,cs(v,a*h**BigInt(m-Math.abs(k))));}return r.some(x=>x!==0n);}
function cross(a,b){return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];}
let ctr={physicalPanels:0,properSubsets:0,pivotAtPhysicalMultiplier:0,kernelBasisVectors:0,polynomialKernelRows:0,rayPolynomialIdentities:0,exactRayCoordinates:0};
for(let D of [1n,2n,3n,5n,7n])for(let n=0;n<3;n++){
 const p=ar(6,i=>BigInt(1+(n*3+i*7)%4)),q=ar(6,i=>BigInt(70+(n*5+i*3)%13)),R=ar(6,i=>BigInt(1+(n*7+i*3)%5)),W=ar(6,i=>BigInt(1+(n*11+i*5)%17));
 p.forEach((x,i)=>assert(36n*D*x*x<q[i]*q[i],"angle bound"));
 const h=p.map((x,i)=>q[i]*q[i]+D*x*x),c=p.map((x,i)=>q[i]*q[i]-D*x*x),s=p.map((x,i)=>2n*x*q[i]),H=h.reduce((a,b)=>a*b,1n);
 const z=cs(c.reduce((a,x,i)=>cmul(a,[x,s[i]],D),[1n,0n]),1n);
 assert(z[1]!==0n&&z[0]*z[0]+D*z[1]*z[1]===H*H,"nonreal unit");
 const G=ar(6,i=>ar(6,j=>{let v=rep(i-j),k=mod(j-1);if(v===-1)return R[i]*(H/h[j])*s[j];if(v===1)return R[i]*(H/h[k])*s[k];if(v===0)return R[i]*(H/(h[k]*h[j]))*(s[k]*c[j]+c[k]*s[j]);return 0n;}));
 ctr.physicalPanels++;
 for(let mask=1;mask<63;mask++){
  const J=ar(6,i=>i).filter(i=>(mask>>i)&1),m=J.length;
  const A=ar(6,i=>ar(6,k=>J.reduce((a,j)=>a+G[i][j]*W[j]*G[k][j],0n)));
  const M=ar(6,i=>ar(6,k=>P(A[i][k],exp(i,k))));
  let I,Delta,Q;
  for(let zmask=1;zmask<64;zmask++){
   let rr=ar(6,i=>i).filter(i=>(zmask>>i)&1);if(rr.length!==m)continue;
   let qq=sub(M,rr,rr),dd=det(qq);
   if(evalNonzero(dd,z,H,D)){I=rr;Delta=dd;Q=qq;break;}
  }
  assert(!!I,"actual proper subset full rank at physical multiplier");ctr.pivotAtPhysicalMultiplier++;
  let B=[];
  for(let l=0;l<6;l++)if(!I.includes(l)){
   const v=ar(6,()=>P());v[l]=Delta;
   I.forEach((i,r)=>{let S=Q.map((row,k)=>row.map((x,j)=>j===r?M[I[k]][l]:x));v[i]=scale(det(S),-1n);});
   for(let i=0;i<6;i++){assert(zero(M[i].reduce((a,x,k)=>plus(a,mul(x,v[k])),P())),"Laurent kernel identity");ctr.polynomialKernelRows++;}
   B.push(v);ctr.kernelBasisVectors++;
  }
  assert(B.length===6-m,"kernel width");
  for(let j of J){
   let ids=[mod(j-1),j,mod(j+1)],rows=[];
   for(let v of B){
    let polys=ids.map(i=>scale(v[i],1n,-exp(i,j))),f=polys.reduce((a,x,k)=>plus(a,scale(x,G[ids[k]][j])),P());
    assert(zero(f),"physical column Laurent identity");ctr.rayPolynomialIdentities++;
    let exps=new Set(polys.flatMap(a=>[...a.keys()]));for(let e of exps)rows.push(polys.map(a=>a.get(e)||0n));
   }
   let r;
   for(let a of rows)for(let b of rows){let c=cross(a,b);if(c.some(x=>x!==0n)){r=c;break;}}
   assert(!!r&&r.every(x=>x!==0n),"rational coefficient rank two");
   for(let k=0;k<3;k++){
    assert(r[k]*G[ids[0]][j]===r[0]*G[ids[k]][j],"exact missing-ray rational reconstruction");ctr.exactRayCoordinates++;
   }
   assert(A[ids[0]][ids[2]]===G[ids[0]][j]*W[j]*G[ids[2]][j],"unique distance-two weight");
  }
  ctr.properSubsets++;
 }
}
console.log(JSON.stringify(ctr));
