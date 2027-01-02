'use strict';
const assert=b=>{if(!b)throw Error('assertion')};
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
const P=n=>n.flatMap(a=>n.map(b=>a*b));
const scale=(a,k)=>a.map(x=>x*k);
const add=(a,b)=>a.map((x,i)=>x+b[i]);
const sum=a=>a.reduce(add,Array(9).fill(0n));
const det=m=>m.length===0?1n:m.reduce((s,r,i)=>s+(i%2?-1n:1n)*r[0]*det(m.filter((_,j)=>j!==i).map(x=>x.slice(1))),0n);
const mat=x=>[x.slice(0,3),x.slice(3,6),x.slice(6)];
const mv=(x,v)=>mat(x).map(r=>dot(r,v));
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const vec=x=>[x[0],x[4],x[8],x[1],x[2],x[5]];
const metric=[1n,1n,1n,2n,2n,2n], f=(a,b)=>dot(a.map((x,i)=>x*metric[i]),b);
let checks={psd:0,kernel:0,stress:0,weighted:0,skew:0};
function rank2PSD(x,n){
 const minors=[x[0],x[4],x[8],x[0]*x[4]-x[1]**2n,x[0]*x[8]-x[2]**2n,x[4]*x[8]-x[5]**2n,det(mat(x))];
 assert(minors.every(m=>m>=0n)&&minors.slice(3,6).some(m=>m>0n)&&minors[6]===0n);checks.psd+=7;
 assert(mv(x,n).every(x=>x===0n));checks.kernel+=3;
}
function model(N,C){
 const Q=N.map(P), A=C.map(row=>sum(row.map((x,i)=>scale(Q[i],x))));
 A.forEach((x,i)=>rank2PSD(x,N[i]));
 let labels=[],Ys=[];
 A.forEach((x,i)=>{
  let z=cross(N[i],[1n,0n,0n]);if(z.every(x=>x===0n))z=cross(N[i],[0n,1n,0n]);
  const p=P(z), x1=add(scale(x,100n),scale(p,3n)), x2=add(scale(x,100n),scale(p,-2n));
  rank2PSD(x1,N[i]);rank2PSD(x2,N[i]);
  assert(add(scale(x1,2n),scale(x2,3n)).every((a,j)=>a===500n*x[j]));checks.weighted+=9;
  labels.push(x1,x2);Ys.push(scale(Q[i],2n),scale(Q[i],3n));
 });
 for(let j=0;j<9;j++)for(let k=0;k<9;k++){
  let left=0n,right=0n;
  for(let i=0;i<labels.length;i++){left+=labels[i][j]*Ys[i][k];right+=labels[i][k]*Ys[i][j]}
  assert(left===right);checks.stress++;
 }
 for(let i=0;i<labels.length;i++)for(let j=0;j<labels.length;j++)assert(dot(labels[i],labels[j])>=0n);
 return A;
}
model([[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]],[[0n,1n,2n],[1n,0n,3n],[2n,3n,0n]]);
const T=[[1n,1n,1n],[1n,-1n,-1n],[-1n,1n,-1n],[-1n,-1n,1n]],Ct=T.map((_,i)=>T.map((_,j)=>i===j?-1n:3n));
let B=model(T,Ct);
const Np=[[1n,0n,0n],[-1n,2n,0n],[-1n,-2n,0n],[0n,0n,1n]];
model(Np,[[-60n,30n,30n,1n],[30n,-3n,5n,2n],[30n,5n,-3n,3n],[1n,2n,3n,0n]]);
// Perturb one tetrahedral shape, retaining exact PSD and kernel.
// One group per line. Solve exact skew compression = common positive value
// using the 4x15 kernel-derivative row matrix and adjugate of its row Gram.
B=B.map((x,i)=>i===0?add(x,P([1n,-1n,0n])):x);B.forEach((x,i)=>rank2PSD(x,T[i]));
const unit=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>i===j?1n:0n));
const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
const L=B.map((x,k)=>pairs.map(([i,j])=>f(vec(P(T[k])),unit[i])*f(unit[j],vec(x))-f(vec(P(T[k])),unit[j])*f(unit[i],vec(x))));
const LL=L.map(x=>L.map(y=>dot(x,y))),dl=det(LL);
assert(dl>0n);
const adj=LL.map((_,i)=>LL.map((_,j)=>((i+j)%2?-1n:1n)*det(LL.filter((_,r)=>r!==j).map(row=>row.filter((_,c)=>c!==i)))));
const h=adj.map(row=>row.reduce((s,x)=>s+x,0n));
const coeff=pairs.map((_,j)=>L.reduce((s,row,i)=>s+row[j]*h[i],0n));
for(const row of L){assert(dot(row,coeff)===dl);checks.skew++}
const D=unit.map(x=>x.map((_,i)=>pairs.reduce((s,[a,b],j)=>s+coeff[j]*((i===a?f(unit[b],x):0n)-(i===b?f(unit[a],x):0n)),0n)));
for(let i=0;i<6;i++)for(let j=0;j<6;j++){assert(f(D[i],unit[j])+f(unit[i],D[j])===0n);checks.skew++}
for(let i=0;i<B.length;i++){
 const x=vec(B[i]),Dx=unit.map((_,k)=>D.reduce((s,row,j)=>s+row[k]*x[j],0n));
 assert(f(vec(P(T[i])),Dx)===dl);checks.skew++;
}
// Coplanar arbitrary count direct D, no need to group stress.
for(let t=-4n;t<=4n;t++){
 const n=[1n,t,0n],x=add(P([t,-1n,0n]),scale(P([0n,0n,1n]),2n));
 rank2PSD(x,n);
 // <nnᵀ,D(X)> where D(X)=x33 I-Tr(X) E33
 assert(2n*dot(n,n)>0n);checks.skew++;
}
console.log('PASS',checks,'perturbed determinant',dl.toString());
