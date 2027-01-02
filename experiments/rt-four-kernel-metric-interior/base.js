'use strict';
const assert=b=>{if(!b)throw Error('assertion')}, abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
const lcm=(a,b)=>abs(a*b)/gcd(a,b);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
const scale=(a,t)=>a.map(x=>x*t),add=(a,b)=>a.map((x,i)=>x+b[i]);
const sum=a=>a.reduce(add,Array(9).fill(0n));
const P=n=>n.flatMap(a=>n.map(b=>a*b));
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const det=m=>m.length===0?1n:m.reduce((s,r,i)=>s+(i%2?-1n:1n)*r[0]*det(m.filter((_,j)=>i!==j).map(x=>x.slice(1))),0n);
const sub=(M,I)=>I.map(i=>I.map(j=>M[i][j]));
const adj=M=>M.map((_,i)=>M.map((_,j)=>(i+j)%2?-det(M.filter((_,r)=>r!==j).map(row=>row.filter((_,c)=>c!==i))):det(M.filter((_,r)=>r!==j).map(row=>row.filter((_,c)=>c!==i)))));
const mat=x=>[x.slice(0,3),x.slice(3,6),x.slice(6)];
const norm=x=>dot(x,x);
const PSD=x=>{let A=mat(x),d=[x[0],x[4],x[8],...[[0,1],[0,2],[1,2]].map(I=>det(sub(A,I))),det(A)];return d.every(x=>x>=0n)&&d.slice(3,6).some(x=>x>0n)&&d[6]===0n};
const dotM=(A,B)=>A.reduce((s,r,i)=>s+dot(r,B[i]),0n);
let count={kernel:0,stress:0,minor2:0,minor3:0,inverse:0,derivative:0,quadratic:0,PSD:0,caseDet:[]};
function stress(N,C){
 const g=N.length,Q=N.map(P),d=det(C);assert(d!==0n);count.caseDet.push(d>0n?1:-1);
 const A=C.map(r=>sum(r.map((c,i)=>scale(Q[i],c))));
 for(let i=0;i<g;i++){
  assert(PSD(A[i]));count.PSD++;
  for(const r of mat(A[i])){assert(dot(r,N[i])===0n);count.kernel++}
 }
 for(let i=0;i<9;i++)for(let j=0;j<9;j++){
  let s=0n,t=0n;for(let k=0;k<g;k++){s+=A[k][i]*Q[k][j];t+=A[k][j]*Q[k][i]}assert(s===t);count.stress++;
 }
 if(g===4){
  for(let i=0;i<g;i++)for(let j=i+1;j<g;j++){assert(det(sub(C,[i,j]))<0n);count.minor2++}
  for(let i=0;i<g;i++){assert(det(sub(C,N.map((_,j)=>j).filter(j=>j!==i)))>0n);count.minor3++}
 }
 const H=adj(C).map(r=>r.map(x=>x*(d>0n?1n:-1n)));
 for(let i=0;i<g;i++)for(let j=0;j<g;j++){
  let x=0n;for(let k=0;k<g;k++)x+=H[i][k]*C[k][j];
  assert(x===(i===j?abs(d):0n));count.inverse++;
 }
 let t=Array(g).fill(0n),Z;
 if(g===3||d<0n){
  let i=H.findIndex((r,j)=>r[j]<0n);assert(i>=0);
  t[i]=1n;let v=cross(N[i],[1n,0n,0n]);if(norm(v)===0n)v=cross(N[i],[0n,1n,0n]);Z=P(v);
 }else{
  let i=0,j=1;
  assert(H[i][i]*H[j][j]-H[i][j]**2n<0n);
  assert(H[j][j]>0n);
  t[i]=H[j][j];t[j]=-H[i][j];Z=P(cross(N[i],N[j]));
 }
 assert(norm(Z)>0n);const delta=t.map(x=>scale(Z,x));
 let first=0n,second=0n;
 for(let i=0;i<g;i++)for(let j=0;j<g;j++){
  first+=H[i][j]*dot(A[i],delta[j]);second+=H[i][j]*dot(delta[i],delta[j]);
 }
 assert(first===0n);count.derivative++;
 assert(second<0n);count.quadratic++;
 let L=1n;while(!A.every((x,i)=>PSD(add(scale(x,L),delta[i]))&&PSD(add(scale(x,L),scale(delta[i],-1n)))))L*=2n;
 count.PSD+=2*g;
 for(const sign of [1n,-1n]){
  const B=A.map((x,i)=>add(scale(x,L),scale(delta[i],sign)));
  const diff=B.map((x,i)=>B.map((y,j)=>dot(x,y)-L*L*dot(A[i],A[j])));
  assert(dotM(H,diff)===second);count.quadratic++;
 }
}
stress([[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]],[[0n,1n,2n],[1n,0n,3n],[2n,3n,0n]]);
const T=[[1n,1n,1n],[1n,-1n,-1n],[-1n,1n,-1n],[-1n,-1n,1n]];
stress(T,T.map((_,i)=>T.map((_,j)=>i===j?-1n:3n)));
const N=[[-4n,5n,-3n],[5n,-4n,-4n],[4n,2n,5n],[-5n,-3n,2n]];
assert(sum(N.map(n=>[...n,0n,0n,0n,0n,0n,0n])).every(x=>x===0n));
const G=N.map(x=>N.map(y=>dot(x,y))),den=G.flat().reduce(lcm,1n);
const C=G.map(r=>r.map(x=>-den/x));
assert(det(C)>0n);stress(N,C);
const NP=[[1n,0n,0n],[-1n,2n,0n],[-1n,-2n,0n],[0n,0n,1n]];
stress(NP,[[-60n,30n,30n,1n],[30n,-3n,5n,2n],[30n,5n,-3n,3n],[1n,2n,3n,0n]]);
console.log('PASS',count);
