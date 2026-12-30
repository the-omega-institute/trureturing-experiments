"use strict";
// Exact controls for the copositive completion local inequality and 5-vertex graph recursion.
const assert=(p,m)=>{if(!p)throw Error(m)};
let rows=0,grid=0,graphs=0,entries=0,traces=0;
for(let A=0n;A<=4n;A++)for(let B=0n;B<=4n;B++)for(let C=0n;C<=4n;C++)
for(let s=0n;s<=3n;s++)for(let t=0n;t<=3n;t++){
 const a=A*A,b=B*B,c=C*C,l1=-A*C+s,l2=-B*C+t,d=A*B;
 for(let x=0n;x<=7n;x++)for(let y=0n;y<=7n;y++){
  let q=a*x*x+b*y*y+2n*d*x*y+2n*l1*x+2n*l2*y+c;
  assert(q===(A*x+B*y-C)**2n+2n*s*x+2n*t*y&&q>=0n,"exact square completion");grid++;
 }
 rows++;
}
const N=5, ar=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const edge=ar(N,i=>ar(N,j=>[i,j])).flat().filter(([i,j])=>i<j);
function complete(V,Q,diag){
 let i,j;outer:for(let a of V)for(let b of V)if(a<b&&Q[a][b]===null){i=a;j=b;break outer;}
 if(i===undefined)return Q.map(r=>r.slice());
 const U=V.filter(x=>x!==i), W=V.filter(x=>x!==j),S=V.filter(x=>x!==i&&x!==j),
 L=complete(U,Q,diag), R=complete(W,Q,diag), C=Q.map(r=>r.slice());
 for(let a of U)for(let b of U)C[a][b]=L[a][b];
 for(let a of W)for(let b of W)C[a][b]=S.includes(a)&&S.includes(b)?(L[a][b]>R[a][b]?L[a][b]:R[a][b]):R[a][b];
 C[i][j]=C[j][i]=diag[i]*diag[j];
 assert(V.every(a=>V.every(b=>Q[a][b]===null||C[a][b]===Q[a][b])),"specified entries");
 for(let a of S)for(let b of S)assert(C[a][b]>=L[a][b]&&C[a][b]>=R[a][b],"overlap monotonic");
 traces++; return C;
}
for(let seed=0;seed<3;seed++){
 const d=ar(N,i=>BigInt((seed*3+i*7)%6)), H=ar(N,i=>ar(N,j=>d[i]*d[j]*BigInt((Math.abs(i-j)===1||Math.abs(i-j)===4)?-1:1)));
 for(let mask=0;mask<1024;mask++){
  const Q=H.map(r=>r.slice());edge.forEach(([i,j],k)=>{if(!((mask>>k)&1))Q[i][j]=Q[j][i]=null;});
  const C=complete(ar(N,i=>i),Q,d);
  for(let i=0;i<N;i++)for(let j=0;j<N;j++){
   assert(C[i][j]!==null&&C[i][j]===C[j][i]&&C[i][j]>=H[i][j],"actual Horn-based copositive completion");entries++;
  }
  graphs++;
 }
}
console.log(JSON.stringify({rows,grid,graphs,entries,recursiveMerges:traces}));
