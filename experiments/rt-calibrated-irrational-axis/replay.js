'use strict';
const assert=b=>{if(!b)throw Error('assertion')};
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
const I=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1n:0n));
const G=[[0n,0n,-1n,0n],[0n,0n,0n,-1n],[1n,0n,0n,0n],[0n,1n,0n,0n]];
const H=[[0n,-1n,0n,0n],[1n,0n,0n,0n],[0n,0n,0n,1n],[0n,0n,-1n,0n]];
const add=(A,B)=>A.map((r,i)=>r.map((x,j)=>x+B[i][j]));
const sc=(A,k)=>A.map(r=>r.map(x=>x*k));
const tr=A=>A[0].map((_,i)=>A.map(r=>r[i]));
const mm=(A,B)=>A.map(r=>tr(B).map(c=>dot(r,c)));
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;};
let counts={norm:0,compat:0,gram:0,psd:0,positive:0,zero:0,distinctClass:0,twoClass:0};
function norm(T,qNumer,qDen){
 const z=mm(tr(T),T);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){assert(qDen*z[i][j]===(i===j?qNumer:0n));counts.norm++}
}
function PSD(B){
 let A=B.map(r=>r.slice());
 while(A.length){
  let p=A[0][0];assert(p>=0n);
  if(p===0n){assert(A[0].every(x=>x===0n));A=A.slice(1).map(r=>r.slice(1));counts.zero++;continue}
  let C=A.slice(1).map((r,i)=>r.slice(1).map((x,j)=>p*x-r[0]*A[0][j+1]));
  let k=C.flat().reduce(gcd,0n);if(k>1n)C=C.map(r=>r.map(x=>x/k));A=C;counts.positive++;
 }
 counts.psd++;
}
const D=144n,den=6n;
const s2=[[1n,6n],[1n,3n],[1n,3n],[1n,2n]];
const s3=[[3n,4n],[1n,4n],[1n,4n],[1n,4n]];
const s5=[[1n,4n],[1n,4n],[3n,4n],[3n,4n]];
const T=add(I,G),U=I,V=add(I,sc(G,-1n)); // T rational actual T/2; V=(T/2)^T U /(1/2)
norm(T,2n,1n);norm(U,1n,1n);norm(V,2n,1n);
assert(tr(T).flat().every((x,i)=>x===V.flat()[i]));counts.compat+=16;
function run(params,labels){
 const {d,q,s,edges}=params;
 let all=[];
 for(const label of labels){
  let blocks=[];
  for(let h=0;h<4;h++){
   let A=Array.from({length:12},()=>Array(12).fill(0n));
   for(let i=0;i<3;i++){
    const [n,k]=s[i][h],num=D*label[i]*n;assert(num%(den*k)===0n);
    for(let j=0;j<4;j++)A[4*i+j][4*i+j]=num/(den*k);
   }
   for(let e=0;e<3;e++){
    const [i,j]=[[0,1],[0,2],[1,2]][e], {M,b,axis}=edges[e];
    const [n,k]=axis===null?[1n,4n]:s[axis][h];
    for(let u=0;u<4;u++)for(let v=0;v<4;v++){
     const num=D*label[3+e]*n*M[u][v],div=den*k*b;
     assert(num%div===0n);A[4*i+u][4*j+v]=A[4*j+v][4*i+u]=num/div;
    }
   }
   PSD(A);blocks.push(A.flat());
  }
  all.push(blocks);
 }
 for(let i=0;i<labels.length;i++)for(let j=0;j<labels.length;j++){
  let got=0n,expected=0n;
  for(let h=0;h<4;h++)got+=dot(all[i][h],all[j][h]);
  for(let k=0;k<3;k++)expected+=d[k]*labels[i][k]*labels[j][k]+2n*q[k]*labels[i][3+k]*labels[j][3+k];
  assert(got*den*den===expected*D*D);counts.gram++;
 }
}
run({d:[2n,2n,3n],q:[1n,1n,2n],s:[s2,s2,s3],edges:[{M:T,b:2n,axis:0},{M:U,b:1n,axis:null},{M:V,b:1n,axis:null}]},
[[6,0,0,0,0,0],[0,6,0,0,0,0],[0,0,6,0,0,0],[6,3,0,6,0,0],[6,3,6,6,6,3],[6,3,6,6,0,0],[12,6,6,12,6,3],[6,3,6,-6,6,-3],[18,18,18,3,3,3],[12,0,12,0,3,0],[0,12,12,0,0,3],[0,0,0,0,0,0]].map(x=>x.map(BigInt)));
const Q2=add(I,G),Q3=add(Q2,H),Q5=add(I,sc(G,2n));
norm(Q2,2n,1n);norm(Q3,3n,1n);norm(Q5,5n,1n);
run({d:[2n,3n,5n],q:[2n,3n,5n],s:[s2,s3,s5],edges:[{M:Q2,b:1n,axis:null},{M:Q3,b:1n,axis:null},{M:Q5,b:1n,axis:null}]},
[[6,0,0,0,0,0],[0,6,0,0,0,0],[0,0,6,0,0,0],[18,18,18,1,-1,1],[12,12,0,1,0,0],[12,0,12,0,1,0],[0,12,12,0,0,1],[0,0,0,0,0,0]].map(x=>x.map(BigInt)));
// Radical class sign-group necessary condition: no nonempty class can have only one sign.
for(let A=0;A<8;A++)for(let B=0;B<8;B++)for(let C=0;C<8;C++){
 const distinct=A!==B&&A!==C&&B!==C,two=A===B&&B!==C;
 if(!distinct&&!two)continue;
 for(let mask=0;mask<8;mask++)for(let E=0;E<8;E++)for(const sign of [1,-1]){
  const groups=Array(8).fill(0);
  groups[A^B^C]|=1;
  if(mask&1)groups[C]|=2;if(mask&2)groups[B]|=2;if(mask&4)groups[A]|=2;
  if(mask===7)groups[E]|=sign===1?1:2;
  const balanced=groups.every(x=>x===0||x===3);
  if(distinct){assert(!balanced);counts.distinctClass++}
  if(two){if(balanced)assert(mask===1||mask===7&&E===A&&sign===1);counts.twoClass++;}
 }
}
console.log('PASS',counts);
