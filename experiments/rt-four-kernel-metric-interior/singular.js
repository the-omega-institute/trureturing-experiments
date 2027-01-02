'use strict';
const assert=b=>{if(!b)throw Error('assertion')};
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),sc=(a,k)=>a.map(x=>x*k),add=(a,b)=>a.map((x,i)=>x+b[i]),sum=a=>a.reduce(add,Array(9).fill(0n));
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const det=m=>m.length===0?1n:m.reduce((s,r,i)=>s+(i%2?-1n:1n)*r[0]*det(m.filter((_,j)=>i!==j).map(x=>x.slice(1))),0n);
const sub=(M,I)=>I.map(i=>I.map(j=>M[i][j]));
const adj=M=>M.map((_,i)=>M.map((_,j)=>(i+j)%2?-det(M.filter((_,r)=>r!==j).map(row=>row.filter((_,c)=>c!==i))):det(M.filter((_,r)=>r!==j).map(row=>row.filter((_,c)=>c!==i)))));
const mat=x=>[x.slice(0,3),x.slice(3,6),x.slice(6)];
const trprod=(a,b)=>a.reduce((s,x,i)=>s+x*b[(i%3)*3+Math.floor(i/3)],0n);
let count={minor:0,kernel:0,relation:0,reconstruct:0,derivative:0,quadratic:0,PSD:0};
function run(N,G,C){
 assert(det(C)===0n);
 for(let i=0;i<4;i++){
  assert(det(sub(C,[0,1,2,3].filter(j=>j!==i)))>0n);count.minor++;
  for(let j=i+1;j<4;j++){assert(det(sub(C,[i,j]))<0n);count.minor++}
 }
 const cov=n=>n.map((x,i)=>G[i]*x),P=n=>n.flatMap(x=>cov(n).map(y=>x*y));
 const Q=N.map(P),A=C.map(r=>sum(r.map((x,i)=>sc(Q[i],x))));
 function rankPSD(x,n){
  const Z=mat(x).map((r,i)=>sc(r,G[i]));
  for(let i=0;i<3;i++){assert(dot(mat(x)[i],n)===0n);count.kernel++;for(let j=0;j<3;j++)assert(Z[i][j]===Z[j][i])}
  const d=[Z[0][0],Z[1][1],Z[2][2],...[[0,1],[0,2],[1,2]].map(I=>det(sub(Z,I))),det(Z)];
  return d.every(x=>x>=0n)&&d.slice(3,6).some(x=>x>0n)&&d[6]===0n;
 }
 A.forEach((x,i)=>{assert(rankPSD(x,N[i]));count.PSD++});
 const gamma=adj(C).map(r=>r[0]);assert(gamma.every(x=>x!==0n));
 for(const r of C){assert(dot(r,gamma)===0n);count.relation++}
 assert(sum(A.map((x,i)=>sc(x,gamma[i]))).every(x=>x===0n));count.relation+=9;
 let i=-1,j=-1;for(let x=0;x<4&&i<0;x++)for(let y=x+1;y<4;y++)if(gamma[x]*gamma[y]>0n){i=x;j=y;break}
 assert(i>=0);const p=[0,1,2,3].find(x=>x!==i&&x!==j),J=[0,1,2,3].filter(x=>x!==p);
 const CJ=sub(C,J),dj=det(CJ),H=adj(CJ);assert(dj>0n);
 for(let x=0;x<3;x++)for(let y=0;y<3;y++)assert(x===y?H[x][y]<0n:H[x][y]>0n);
 for(let x=0;x<3;x++){
  const R=add(sc(Q[J[x]],gamma[p]),sc(Q[p],-gamma[J[x]]));
  const HA=sum(J.map((k,y)=>sc(A[k],H[x][y])));
  assert(sc(R,dj).every((z,k)=>z===gamma[p]*HA[k]));count.reconstruct+=9;
 }
 const z=cross(cov(N[i]),cov(N[j]));assert(dot(z,z)>0n);
 const Z=P(z),delta=A.map((_,k)=>sc(Z,k===i?gamma[j]:k===j?-gamma[i]:0n));
 assert(sum(delta.map((x,k)=>sc(x,gamma[k]))).every(x=>x===0n));count.relation+=9;
 let first=0n,second=0n;
 for(let x=0;x<3;x++)for(let y=0;y<3;y++){
  first+=H[x][y]*trprod(A[J[x]],delta[J[y]]);second+=H[x][y]*trprod(delta[J[x]],delta[J[y]]);
 }
 assert(first===0n);count.derivative++;assert(second<0n);count.quadratic++;
 let L=1n;
 while(!A.every((x,k)=>rankPSD(add(sc(x,L),delta[k]),N[k])&&rankPSD(add(sc(x,L),sc(delta[k],-1n)),N[k])))L*=2n;
 count.PSD+=8;
 for(const s of [-1n,1n]){
  const B=A.map((x,k)=>add(sc(x,L),sc(delta[k],s)));
  let diff=0n;
  for(let x=0;x<3;x++)for(let y=0;y<3;y++)diff+=H[x][y]*(trprod(B[J[x]],B[J[y]])-L*L*trprod(A[J[x]],A[J[y]]));
  assert(diff===second);count.quadratic++;
 }
}
run([[1n,1n,1n],[1n,-1n,-1n],[-1n,1n,-1n],[-1n,-1n,1n]],[10n,8n,6n],[[-1n,6n,3n,2n],[6n,-1n,2n,3n],[3n,2n,-1n,6n],[2n,3n,6n,-1n]]);
run([[1n,0n,0n],[-1n,2n,0n],[-1n,-2n,0n],[0n,0n,1n]],[1n,1n,1n],[[-60n,30n,30n,30n],[30n,-3n,5n,3n],[30n,5n,-3n,31n],[30n,3n,31n,0n]]);
console.log('PASS',count);
