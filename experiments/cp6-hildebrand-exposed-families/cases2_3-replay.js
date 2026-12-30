// BigInt rational controls for the literal Case2/3 phase and moment reconstructions.
"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)},ar=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const rat=(x,y=1n)=>{assert(y!==0n,"den");if(y<0n){x=-x;y=-y}let g=gcd(x,y);return[x/g,y/g]};
const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const cosSin=(p,q)=>[rat(q*q-p*p,q*q+p*p),rat(2n*p*q,q*q+p*p)];
const phaseAdd=(a,b)=>[sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))];
const cp=(a,b)=>a.reduce((s,x,i)=>add(s,mul(x,b[i])),rat(0n));
let ctr={charts:0,activePanels:0,isolated:0,distinct:0,zeroFactors:0,moment:0,exactRecovery:0,residual:0};
for(let type of [2,3])for(let t=0;t<60;t++){
 let q=BigInt(29+t%9),ph1=cosSin(BigInt(1+t%4),q);
 let ps=type===2?[cosSin(2n,q),cosSin(5n,q)]:[cosSin(7n,q),cosSin(5n,q),cosSin(2n,q)];
 let ids=type===2?[2,3]:[1,2,3],pairs=type===2?[[0,1],[0,2],[0,3],[1,4]]:[[0,1],[0,2],[0,3]];
 let S=ar(6,i=>ar(6,j=>rat(i===j?1n:0n)));
 const set=(i,j,x)=>S[i][j]=S[j][i]=x;
 for(let i=1;i<4;i++)set(0,i,rat(-1n));
 for(let i=1;i<4;i++)for(let j=i+1;j<4;j++)set(i,j,rat(1n));
 set(4,5,neg(ph1[0]));
 for(let l=0;l<ids.length;l++){let i=ids[l],p=ps[l];set(i,4,phaseAdd(ph1,p)[0]);set(i,5,neg(p[0]))}
 if(type===2){set(0,4,rat(1n));set(1,4,rat(-1n));set(0,5,ps[0][0]);set(1,5,ph1[0])}
 else{set(0,4,neg(phaseAdd(ph1,ps[0])[0]));set(0,5,ps[2][0])}
 const y=ids.map((i,l)=>ar(6,j=>j===i?ph1[1]:j===4?ps[l][1]:j===5?phaseAdd(ph1,ps[l])[1]:rat(0n)));
 const pv=pairs.map(e=>ar(6,i=>rat(BigInt(e.includes(i)))));
 for(let p of pv)for(let v of y){assert(cp(v,S.map(r=>cp(r,p)))[0]>0n,"pair/triple");ctr.isolated++}
 for(let i=0;i<ids.length;i++)for(let j=i+1;j<ids.length;j++){
  assert(cp(y[i],S.map(r=>cp(r,y[j])))[0]>0n,"triple pair");ctr.isolated++;
  assert(!eq(div(y[i][4],y[i][5]),div(y[j][4],y[j][5])),"distinct ratios");ctr.distinct++;
 }
 let rv=[...pv,ar(6,i=>rat(BigInt(i===0?6:i===1?1:i===2?2:i===3?3:0)))];
 if(type===2)rv.push(ar(6,i=>rat(BigInt(i===1?5:i===0?2:i===4?3:0))));
 for(let v of [...y,...rv]){assert(cp(v,S.map(r=>cp(r,v)))[0]===0n,"actual exposing zero");ctr.zeroFactors++}
 let scales=ar(6,i=>rat(BigInt(1+(t*5+i*7)%7),BigInt(1+(i*3+t)%4)));
 let tr=y.map(v=>v.map((x,i)=>mul(x,scales[i]))),rr=rv.map(v=>v.map((x,i)=>mul(x,scales[i])));
 for(let mask=0;mask<(1<<ids.length);mask++){
  let J=ar(ids.length,i=>i).filter(i=>mask>>i&1),M=rr.map((v,i)=>({v,w:rat(BigInt((i*3+t)%5))}));
  let weights=tr.map((v,i)=>rat(BigInt(1+(t+i*7)%17),BigInt(1+(t*i)%5)));
  let actual=J.map(i=>({v:tr[i],w:weights[i]})),all=[...M,...actual],
      gram=arr=>ar(6,i=>ar(6,j=>arr.reduce((s,o)=>add(s,mul(o.w,mul(o.v[i],o.v[j]))),rat(0n))));
  let A=gram(all),r=J.map(i=>div(A[ids[i]][4],A[ids[i]][5])),m=J.length,mom=[A[5][5],A[4][5],A[4][4]];
  let pw=(x,k)=>k===0?rat(1n):k===1?x:mul(x,x);
  let sys=ar(m,k=>[...r.map(x=>pw(x,k)),mom[k]]);
  for(let j=0;j<m;j++){
   let i=sys.findIndex((row,k)=>k>=j&&row[j][0]);assert(i>=0,"Vandermonde");
   [sys[i],sys[j]]=[sys[j],sys[i]];let d=sys[j][j];sys[j]=sys[j].map(x=>div(x,d));
   for(let k=0;k<m;k++)if(k!==j){let v=sys[k][j];sys[k]=sys[k].map((x,i)=>sub(x,mul(v,sys[j][i])))}
  }
  let out=J.map((i,k)=>({w:sys[k][m],v:ar(6,j=>j===ids[i]?div(A[j][5],sys[k][m]):j===4?r[k]:j===5?rat(1n):rat(0n))}));
  let B=gram(out),C=gram(actual),R=gram(M);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++){assert(eq(B[i][j],C[i][j]),"exact triple group");ctr.exactRecovery++;assert(eq(sub(A[i][j],B[i][j]),R[i][j]),"actual residual");ctr.residual++}
  for(let j=0;j<m;j++){assert(eq(sys[j][m],mul(weights[J[j]],mul(tr[J[j]][5],tr[J[j]][5]))),"moment weight");ctr.moment++}
  ctr.activePanels++;
 }
 ctr.charts++;
}
console.log("PASS",JSON.stringify(ctr));
