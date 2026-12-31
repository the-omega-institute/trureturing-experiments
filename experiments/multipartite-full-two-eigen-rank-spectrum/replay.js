"use strict";
const assert=(v,m)=>{if(!v)throw Error(m)};
let panels=0,tight=0;
for(let N=3;N<=128;N++)for(let r=1;r<=Math.floor(N/2);r++)
 for(let p=1;p<=r;p++)for(let q=1;q<=r;q++){
  if(p+q>=N)continue;
  let ones=r-p,zeros=N-r-p;
  let available=p+Math.min(ones,zeros)+(ones+zeros>0?1:0);
  assert(available>=q+1,"CS compression dimension");
  if(available===q+1)tight++;
  panels++;
 }
assert(panels===2884896&&tight===89439,"literal coverage");
const P=100003,mod=x=>(x%P+P)%P;
function inverse(a){let x=1,e=P-2;for(let b=mod(a);e;e>>=1,b=b*b%P)if(e&1)x=x*b%P;return x}
function rank(M){let n=M.length,r=0;for(let c=0;c<n;c++){
 let k=r;while(k<n&&M[k][c]===0)k++;
 if(k===n)continue;
 [M[k],M[r]]=[M[r],M[k]];
 let u=inverse(M[r][c]);for(let j=c;j<n;j++)M[r][j]=M[r][j]*u%P;
 for(let i=r+1;i<n;i++){let v=M[i][c];if(v)for(let j=c;j<n;j++)M[i][j]=mod(M[i][j]-v*M[r][j]);}
 r++;
 }return r;}
let cycs=0;
for(let q=1;q<=36;q++){
 let z=inverse(q+1);
 const profiles=[
 Array.from({length:q+1},(_,i)=>i+1),
 Array.from({length:q+1},(_,i)=>(i+1)**2),
 Array.from({length:q+1},(_,i)=>17*(i+1)+(i+1)**3)];
 for(let d of profiles){
  assert(new Set(d.map(mod)).size===q+1,"distinct mod p");
  const T=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>mod((i===j?d[j]:0)+(d[q]-d[j])*z)));
  for(let a=0;a<=q;a++){
   let v=Array.from({length:q},(_,i)=>mod((a===i?1:0)-z));
   const K=Array.from({length:q},()=>Array(q).fill(0));
   for(let j=0;j<q;j++){
    for(let i=0;i<q;i++)K[i][j]=v[i];
    v=T.map(row=>row.reduce((s,x,i)=>(s+x*v[i])%P,0));
   }
   assert(rank(K)===q,"hyperplane cyclicity");
   cycs++;
  }
 }
}
assert(cycs===2106,"cyclic panels coverage");
console.log("PASS",panels,"CS dimension panels;",tight,"tight;",cycs,"exact hyperplane cyclicity matrices modulo",P);
