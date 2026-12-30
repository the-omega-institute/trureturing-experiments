// Exact BigInt controls for literal Case1 compatibility and rational extraction.
// Use normalized rational angle charts and integer row scales.
"use strict";
const ar=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const assert=(x,m)=>{if(!x)throw Error(m)};
const edge=[[0,1],[0,2],[0,3],[1,4],[2,5]],stars=[[0,1,2],[0,3],[1,4]];
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const rat=(x,y=1n)=>{assert(y!==0n,"denom");if(y<0n){x=-x;y=-y}let g=gcd(x,y);return[x/g,y/g]};
const add=(a,b)=>rat(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
function det(M){if(!M.length)return rat(1n);let r=rat(0n);for(let j=0;j<M.length;j++){let v=mul(M[0][j],det(M.slice(1).map(a=>a.filter((_,k)=>k!==j))));r=add(r,j%2?neg(v):v)}return r}
let counts={panels:0,incompat:0,tripleCross:0,zeroFactors:0,extract:0,edgeReadout:0,schur:0,minors:0};
const P=ar(6,i=>ar(5,j=>BigInt(edge[j].includes(i))));
for(let t=0;t<300;t++){
 let a=BigInt(1+t%5),b=BigInt(28+t%7),c=BigInt(1+(t*3)%8),d=BigInt(30+(t*5)%11);
 let h=a*a+b*b,k=c*c+d*d,C1=b*b-a*a,S1=2n*a*b,C2=d*d-c*c,S2=2n*c*d,H=h*k;
 let c1=C1*k,c2=C2*h,c12=C1*C2-S1*S2,s12=S1*C2+C1*S2;
 assert([c1,c2,c12].every(x=>-H<x&&x<H),"strict cos");
 let S=[[H,-H,-H,-H,H,H],[-H,H,H,H,-H,c2],[-H,H,H,H,c2,-H],[-H,H,H,H,-c1,c12],[H,-H,c2,-c1,H,-c2],[H,c2,-H,c12,-c2,H]];
 let z=[0n,0n,0n,S2*h,s12,S1*k];
 assert(z.slice(3).every(x=>x>0n),"positive triple");
 let action=x=>S.map(r=>r.reduce((v,y,i)=>v+y*x[i],0n));
 const pair=ar(5,j=>P.map(r=>r[j]));
 for(let i=0;i<5;i++){
  let q=action(pair[i]);assert(q.every(v=>v>=0n),"copositive pair action");assert(q.reduce((v,y,j)=>v+y*z[j],0n)>0n,"triple incompatible");counts.tripleCross++;
 }
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(edge[i].every(x=>!edge[j].includes(x))){
  let q=action(pair[i]);assert(q.reduce((v,y,k)=>v+y*pair[j][k],0n)>0n,"disjoint incompatible");counts.incompat++;
 }
 let av=[];
 for(let i=0;i<5;i++)if((t+i)%4!==0)av.push(ar(5,j=>i===j?BigInt(1+(t*i)%5):0n));
 for(let star of stars)av.push(ar(5,i=>star.includes(i)?BigInt((t*7+i*5)%5):0n));
 let yv=av.map(a=>P.map(r=>r.reduce((v,x,i)=>v+x*a[i],0n)));
 let mult=BigInt(t%4),scale=ar(6,i=>BigInt(1+(t*5+i*7)%7));
 if(mult)yv.push(z.map(x=>x*mult));
 for(let y of yv){assert(y.reduce((v,x,i)=>v+x*action(y)[i],0n)===0n,"actual zero");counts.zeroFactors++}
 let xv=yv.map(y=>y.map((x,i)=>x*scale[i]));
 let A=ar(6,i=>ar(6,j=>xv.reduce((v,x)=>v+x[i]*x[j],0n)));
 let zorig=z.map((x,i)=>x*mult*scale[i]);
 let B=ar(6,i=>ar(6,j=>zorig[i]*zorig[j]));
 if(mult){
  let alpha=rat(A[3][4]*A[3][5],A[4][5]),g=[0,0,0,1].map(x=>rat(BigInt(x)));
  g.push(rat(A[4][5],A[3][5]),rat(A[4][5],A[3][4]));
  for(let i=0;i<6;i++)for(let j=0;j<6;j++){assert(eq(mul(alpha,mul(g[i],g[j])),rat(B[i][j])),"triple extraction");counts.extract++}
 }else assert(A[3][4]===0n&&A[3][5]===0n&&A[4][5]===0n,"inactive");
 const R=ar(6,i=>ar(6,j=>rat(A[i][j]-B[i][j],scale[i]*scale[j])));
 // Left inverse of P on range, exact leaf recovery:
 // a3=y4, a4=y5, a2=y3, a0=y1-y4, a1=y2-y5 (0-based)
 const L=[[0,1,0,0,-1,0],[0,0,1,0,0,-1],[0,0,0,1,0,0],[0,0,0,0,1,0],[0,0,0,0,0,1]];
 let T=ar(5,i=>ar(5,j=>R.reduce((v,r,m)=>r.reduce((w,x,n)=>add(w,mul(rat(BigInt(L[i][m]*L[j][n])),x)),v),rat(0n))));
 for(let i=0;i<5;i++)for(let j=0;j<5;j++){assert(eq(T[i][j],rat(av.reduce((v,a)=>v+a[i]*a[j],0n))),"edge Gram");counts.edgeReadout++}
 for(let leaf of [4,3]){
  let i=leaf,j=leaf===4?1:0,a=T[i][i],b=T[i][j];
  assert(T[i].every((x,k)=>k===i||k===j||x[0]===0n),"leaf");
  if(a[0])T[j][j]=sub(T[j][j],div(mul(b,b),a));else assert(b[0]===0n,"zero pivot");
  T[i]=T[i].map(()=>rat(0n));for(let r of T)r[i]=rat(0n);counts.schur++;
 }
 for(let mask=1;mask<8;mask++){
  let ix=ar(3,i=>i).filter(i=>mask>>i&1);
  assert(det(ix.map(i=>ix.map(j=>T[i][j])))[0]>=0n,"PSD core");
  counts.minors++;
 }
 assert(T.slice(0,3).every(r=>r.slice(0,3).every(x=>x[0]>=0n)),"DNN core");
 counts.panels++;
}
console.log("PASS",JSON.stringify(counts));
