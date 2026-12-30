// Exact modular upper bound on degree <=5 kernel of M=R ⊙ S, R,S in SO(3).
// No numerical approximation; rational lifts of all samples have denominator units mod1009.
"use strict";
const p=1009;
const mod=x=>((x%p)+p)%p;
const assert=(v,s)=>{if(!v)throw Error(s)};
for(let d=2;d*d<=p;d++)assert(p%d!==0,"prime");
function pow(a,n){let r=1;while(n){if(n&1)r=r*a%p;a=a*a%p;n>>=1}return r}
function inv(a){assert(a!==0,"inverse");return pow(a,p-2)}
let seed=5;
function rand(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%p}
function rot(){while(true){
  const [a,b,c,d]=[rand(),rand(),rand(),rand()],n=mod(a*a+b*b+c*c+d*d);
  if(!n)continue;
  const x=[a*a+b*b-c*c-d*d,2*(b*c-a*d),2*(b*d+a*c),2*(b*c+a*d),a*a-b*b+c*c-d*d,2*(c*d-a*b),2*(b*d-a*c),2*(c*d+a*b),a*a-b*b-c*c+d*d];
  const R=x.map(v=>mod(v*inv(n)));
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)assert(mod(R[3*i]*R[3*j]+R[3*i+1]*R[3*j+1]+R[3*i+2]*R[3*j+2])===(i===j?1:0),"rotation row");
  assert(det(R)===1,"rotation determinant");
  return R;
}}
function det(x){return mod(x[0]*(x[4]*x[8]-x[5]*x[7])-x[1]*(x[3]*x[8]-x[5]*x[6])+x[2]*(x[3]*x[7]-x[4]*x[6]))}
function quintic(x,k){const rows=[0,1,2].map(i=>x.slice(3*i,3*i+3));const a=rows[k],b=rows[(k+1)%3],c=rows[(k+2)%3];const Q=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)Q.push(mod((i===j?0:a[3-i-j])-b[i]*c[j]-c[i]*b[j]));return det(Q)}
const mon=[];
function rec(a,left){if(a.length===9){mon.push(a);return}for(let k=0;k<=left;k++)rec([...a,k],left-k)}
rec([],5);
assert(mon.length===2002,"monomial dimension");
const groups=Array.from({length:16},()=>[]);
for(const m of mon){let r=[0,0,0],c=[0,0,0];m.forEach((v,i)=>{r[Math.floor(i/3)]^=v%2;c[i%3]^=v%2});let key=((r[0]^r[2])<<3)|((r[1]^r[2])<<2)|((c[0]^c[2])<<1)|(c[1]^c[2]);groups[key].push(m)}
const pts=[];
for(let i=0;i<220;i++){let a=rot(),b=rot(),m=a.map((v,j)=>v*b[j]%p);let tr=[0,1,2,3,4,5,6,7,8].map(j=>m[3*(j%3)+Math.floor(j/3)]);for(let j=0;j<3;j++)assert(quintic(m,j)===0&&quintic(tr,j)===0,"six determinant identities");pts.push(m.map(x=>[1,x,x*x%p,pow(x,3),pow(x,4),pow(x,5)]))}
const ranks=[];
for(let key=0;key<16;key++){const mons=groups[key];let rows=pts.map(q=>mons.map(m=>m.reduce((a,v,i)=>a*q[i][v]%p,1)));let cols=mons.length,k=0;
  for(let j=0;j<cols;j++){
    let l=k;while(l<rows.length&&rows[l][j]===0)l++;if(l===rows.length)continue;
    [rows[l],rows[k]]=[rows[k],rows[l]];let v=inv(rows[k][j]);for(let i=j;i<cols;i++)rows[k][i]=rows[k][i]*v%p;
    for(let l=0;l<rows.length;l++){if(l===k)continue;let w=rows[l][j];if(w)for(let i=j;i<cols;i++)rows[l][i]=mod(rows[l][i]-w*rows[k][i])}
    k++;
  }
  ranks.push([key,cols,k,cols-k]);
}
assert(ranks.reduce((s,r)=>s+r[2],0)===1996,"summed rank");
assert(JSON.stringify(ranks.map(r=>r[3]))===JSON.stringify([0,1,1,1,1,0,0,0,1,0,0,0,1,0,0,0]),"character dimensions");
console.log(JSON.stringify({p,points:220,six_determinant_checks:1320,ranks,total_rank:1996,kernel_dimension_upper:6}));
