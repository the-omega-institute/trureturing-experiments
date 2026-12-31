// Exact 7x7 dimension-raising replay in Z[sqrt(5)].
// All entries are pairs (a,b) for a+b sqrt(5).
const n=7, z=[0n,0n], one=[1n,0n];
const add=([a,b],[c,d])=>[a+c,b+d];
const neg=([a,b])=>[-a,-b];
const mul=([a,b],[c,d])=>[a*c+5n*b*d,a*d+b*c];
const eq=([a,b],[c,d])=>a===c&&b===d;
const q=x=>[BigInt(x),0n];
const tr=A=>A[0].map((_,j)=>A.map(r=>r[j]));
const mm=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,i)=>add(s,mul(x,B[i][j])),z)));
const N=[[0,-81,4,22,8,34],[81,0,-22,4,-34,8],[-4,22,0,-41,4,78],[-22,-4,41,0,-78,4],[-8,34,-4,78,0,31],[-34,-8,-78,-4,-31,0]];
const C=[[0,1,1,1,1,1],[1,0,1,-1,-1,1],[1,1,0,1,-1,-1],[1,-1,1,0,1,-1],[1,-1,-1,1,0,1],[1,1,-1,-1,1,0]];
const pad=(A,d)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<6&&j<6?q(A[i][j]):i===6&&j===6?d:z));
const rot=p=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>
 q(i===j?i===p||i===6?24:25:i===p&&j===6?-7:i===6&&j===p?7:0)));
const U=(A,d)=>mm(mm(rot(0),pad(A,d)),tr(rot(1)));
const chk=(b,s)=>{if(!b)throw Error(s)};
let checks=0;
const verify=(A,d)=>{
 const G=mm(A,tr(A)),ds=mul(q(625*625),mul(d,d));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  chk(eq(A[i][j],z)===(i===j&&i<6||i===6&&j===0||i===1&&j===6),"zero mask");
  chk(eq(G[i][j],i===j?ds:z),"exact Gram");
  checks+=2;
 }
};
const A=U(N,q(91)),B=U(C,[0n,1n]);
verify(A,q(91));verify(B,[0n,1n]);
// Differential columns cleared by a nonzero common scale.
const deriv=M=>{
 const cols=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
  let col=[];
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
   col.push(mul(M[i][j],i===a?M[b][j]:i===b?neg(M[a][j]):z));
  }
  cols.push(col);
 }
 return Array.from({length:n*n},(_,i)=>cols.map(c=>c[i]));
};
const p=1009n;
for(let d=2n;d*d<=p;d++)chk(p%d!==0n,"prime");
const mod=x=>((x%p)+p)%p;
let root=0n;while(root<p&&mod(root*root)!==5n)root++;
chk(root<p&&root!==0n,"quadratic residue");
const inv=x=>{let r=1n,e=p-2n,a=mod(x);while(e){if(e&1n)r=mod(r*a);a=mod(a*a);e>>=1n;}return r};
const rank=M=>{
 M=M.map(r=>r.map(([a,b])=>mod(a+b*root)));
 let k=0;
 for(let j=0;j<M[0].length;j++){
  let h=M.findIndex((r,i)=>i>=k&&r[j]!==0n);
  if(h<0)continue;
  [M[k],M[h]]=[M[h],M[k]];let a=inv(M[k][j]);
  M[k]=M[k].map(x=>mod(a*x));
  for(let i=k+1;i<M.length;i++){let b=M[i][j];M[i]=M[i].map((x,t)=>mod(x-b*M[k][t]));}
  k++;
 }
 return k;
};
const ranks=[rank(deriv(A)),rank(deriv(B))];
chk(ranks[0]===20&&ranks[1]===21,"modular rank lower bound");checks+=2;
// Upper bound for A: exact nonzero tangent kernel rotated from diag(I6,0).
const K=mm(mm(rot(0),pad(Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>i===j?1:0)),z)),tr(rot(1)));
const TK=mm(tr(A),K),KT=tr(TK);
chk(K.some(r=>r.some(x=>!eq(x,z))),"nonzero kernel");
for(let i=0;i<n;i++)for(let j=0;j<n;j++){
 chk(eq(add(TK[i][j],KT[i][j]),z),"tangent");
 chk(eq(mul(A[i][j],K[i][j]),z),"derivative zero");
 checks+=2;
}
console.log(JSON.stringify({checks:checks+1,modulus:String(p),sqrt5:String(root),rankSkew:ranks[0],rankSymmetric:ranks[1]}));