// Exact integer replay for Chterental–Đoković Problem 6.1, zero-pattern persistence.
const n=6;
const N=[
[0,-81,4,22,8,34],[81,0,-22,4,-34,8],[-4,22,0,-41,4,78],
[-22,-4,41,0,-78,4],[-8,34,-4,78,0,31],[-34,-8,-78,-4,-31,0]
].map(r=>r.map(BigInt));
const C=[
[0,1,1,1,1,1],[1,0,1,-1,-1,1],[1,1,0,1,-1,-1],
[1,-1,1,0,1,-1],[1,-1,-1,1,0,1],[1,1,-1,-1,1,0]
].map(r=>r.map(BigInt));
const check=(b,m)=>{if(!b)throw Error(m)};
let checks=0;
const verify=(M,d,skew)=>{
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  check((M[i][j]===0n)===(i===j),"exact zero pattern");
  check(M[i][j]===(skew?-M[j][i]:M[j][i]),"symmetry");
  check(M[i].reduce((s,a,k)=>s+a*M[j][k],0n)===(i===j?d:0n),"orthogonality");
  checks+=3;
 }
};
verify(N,8281n,true);verify(C,5n,false);
// Columns of derivative in the standard skew basis E_ab-E_ba, a<b,
// multiplied by a harmless scalar (denominator/2 cleared).
const derivative=M=>{
 const cols=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++) {
  let col=[];
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
   col.push(M[i][j]*(i===a?M[b][j]:i===b?-M[a][j]:0n));
  }
  cols.push(col);
 }
 return Array.from({length:n*n},(_,k)=>cols.map(c=>c[k]));
};
// Exact rank by fraction-free row elimination, scaling only by nonzero pivots.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const rank=A=>{
 A=A.map(r=>r.slice());let p=0;
 for(let j=0;j<A[0].length;j++){
  let k=A.findIndex((r,i)=>i>=p&&r[j]!==0n);
  if(k<0)continue;
  [A[p],A[k]]=[A[k],A[p]];
  for(let i=p+1;i<A.length;i++){
   if(!A[i][j])continue;
   let a=A[p][j], b=A[i][j];
   A[i]=A[i].map((x,t)=>a*x-b*A[p][t]);
   const g=A[i].reduce(gcd,0n);
   if(g)A[i]=A[i].map(x=>x/g);
  }
  p++;
 }
 return p;
};
const ranks=[rank(derivative(N)),rank(derivative(C))];
check(ranks[0]===14&&ranks[1]===15,"exact differential rank");
checks+=2;
console.log(JSON.stringify({matrixAndRankChecks:checks,rankSkew:ranks[0],rankSymmetric:ranks[1]}));
