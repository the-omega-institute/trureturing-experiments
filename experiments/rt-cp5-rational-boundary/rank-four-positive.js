"use strict";
// Exact rational (integer after clearing denominators) readout and rank-two allocation controls.
// Pair-only lift examples need not themselves lie on a physical exposed face;
// they verify the exact affine recovery used once the analytic contact restrictions are established.
const ar=(n,f)=>Array.from({length:n},(_,i)=>f(i)), assert=(p,m)=>{if(!p)throw Error(m)};
const mat=(n,m)=>ar(n,()=>ar(m,()=>0n)),tr=A=>ar(A[0].length,i=>A.map(r=>r[i]));
const mul=(A,B)=>ar(A.length,i=>ar(B[0].length,j=>A[i].reduce((s,x,k)=>s+x*B[k][j],0n)));
const add=(A,B,s=1n)=>A.map((r,i)=>r.map((x,j)=>x+s*B[i][j]));
const eq=(A,B)=>A.every((r,i)=>r.every((x,j)=>x===B[i][j]));
const det=A=>{if(!A.length)return 1n;return A[0].reduce((s,x,j)=>s+x*(-1n)**BigInt(j)*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n);};
const comp=T=>T.map((r,i)=>r.map((x,j)=>i===j?x:-x));
let ctr={prism:0,pyramid:0,readoutChecks:0,rankTwoPencils:0,detDegreeChecks:0,edgeFactors:0};
function factorT(n,edges,seed){
 let T=mat(n,n);for(let [a,b]of edges){
  let x=1n+BigInt((a*3+b*7+seed)%5),y=1n+BigInt((b*3+a*5+seed*3)%7);
  let v=ar(n,i=>i===a?x:i===b?y:0n);T=add(T,v.map(x=>v.map(y=>x*y)));ctr.edgeFactors++;
 }
 for(let i=0;i<n;i++)T[i][i]+=BigInt((i*5+seed)%4);return T;
}
function checkRankTwo(C0,C1){
 let n=C0.length;for(let mask=1;mask<2**n;mask++){
  let I=ar(n,i=>i).filter(i=>(mask>>i)&1),a=ar(5,s=>det(I.map(i=>I.map(j=>C0[i][j]+BigInt(s)*C1[i][j]))));
  assert(a[3]-3n*a[2]+3n*a[1]-a[0]===0n&&a[4]-3n*a[3]+3n*a[2]-a[1]===0n,"principal determinant degree ≤2");ctr.detDegreeChecks++;
 }ctr.rankTwoPencils++;
}
for(let seed=0;seed<24;seed++){
 let n=6,m=3,idx=(i,j)=>i*m+j,R=ar(5,k=>ar(n,t=>BigInt(k===Math.floor(t/3)||k===2+t%3)));
 let j0=seed%3,kl=ar(3,i=>i).filter(i=>i!==j0),[k,l]=kl,edges=[[idx(0,j0),idx(1,j0)]];
 for(let j of kl){let i=(j+seed)%2;edges.push([idx(i,j0),idx(i,j)]);}
 edges.push([idx(0,k),idx(0,l)],[idx(1,k),idx(1,l)]);
 let T=factorT(n,edges,seed),A=mul(mul(R,T),tr(R)),s=T[idx(0,k)][idx(0,l)],T0=mat(n,n),T1=mat(n,n);
 for(let [a,b]of edges){
  if(a%3===b%3)T0[a][b]=T0[b][a]=A[0][1];
  else if(a%3!==j0&&b%3!==j0){
   if(a<3){T1[a][b]=T1[b][a]=1n;}
   else {T0[a][b]=T0[b][a]=A[2+k][2+l];T1[a][b]=T1[b][a]=-1n;}
  }else T0[a][b]=T0[b][a]=A[2+a%3][2+b%3];
 }
 for(let t=0;t<n;t++){T0[t][t]=A[Math.floor(t/3)][2+t%3]-T0[t].reduce((a,b)=>a+b,0n);T1[t][t]=-T1[t].reduce((a,b)=>a+b,0n);}
 assert(eq(add(T0,T1,s),T),"prism exact recovery");
 assert(eq(mul(mul(R,T0),tr(R)),A)&&eq(mul(mul(R,T1),tr(R)),mat(5,5)),"prism fixed moments");ctr.readoutChecks+=3;ctr.prism++;
 checkRankTwo(comp(T0),comp(T1));
}
for(let seed=0;seed<24;seed++){
 let n=5,idx=(i,j)=>2*i+j,R=ar(5,k=>ar(n,t=>BigInt(t===4?k===4:k===Math.floor(t/2)||k===2+t%2)));
 let j0=seed%2,i0=Math.floor(seed/2)%2,edges=[[idx(0,j0),idx(1,j0)],[idx(i0,0),idx(i0,1)],...ar(4,t=>[t,4])];
 let T=factorT(n,edges,seed),A=mul(mul(R,T),tr(R)),s=T[0][4],T0=mat(n,n),T1=mat(n,n);
 for(let [a,b]of edges.slice(0,2))T0[a][b]=T0[b][a]=a%2===b%2?A[0][1]:A[2][3];
 for(let t=0;t<4;t++)T0[t][t]=A[Math.floor(t/2)][2+t%2]-T0[t].reduce((a,b)=>a+b,0n);
 T0[4][4]=A[4][4];
 let y=[0n,A[4][0],A[4][2],A[4][1]-A[4][2]],v=[1n,-1n,-1n,1n];
 for(let t=0;t<4;t++){T0[t][4]=T0[4][t]=y[t];T1[t][4]=T1[4][t]=v[t];}
 assert(eq(add(T0,T1,s),T),"pyramid exact recovery");
 assert(eq(mul(mul(R,T0),tr(R)),A)&&eq(mul(mul(R,T1),tr(R)),mat(5,5)),"pyramid fixed moments");ctr.readoutChecks+=3;ctr.pyramid++;
 checkRankTwo(comp(T0),comp(T1));
}
// Why rank <=2 matters: higher-rank rational pencil can have sole irrational feasible parameter sqrt(2).
// diag of blocks [[1,s],[s,2]], [[s+1,1],[1,s-1]] requires 2-s²>=0, s²-2>=0 and s>=1.
assert(det([[1n,1n],[1n,2n]])===1n&&det([[2n,1n],[1n,0n]])===-1n,"counterexample signs at 1");
assert(det([[1n,2n],[2n,2n]])===-2n&&det([[3n,1n],[1n,1n]])===2n,"counterexample signs at 2");
console.log(JSON.stringify(ctr));
