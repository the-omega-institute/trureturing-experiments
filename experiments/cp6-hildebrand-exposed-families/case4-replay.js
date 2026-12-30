// BigInt rational controls for the literal Case2/3 phase and moment reconstructions.
"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)},ar=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const rat=(x,y=1n)=>{assert(y!==0n,"den");if(y<0n){x=-x;y=-y}let g=gcd(x,y);return[x/g,y/g]};
const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const cosSin=(p,q)=>[rat(q*q-p*p,q*q+p*p),rat(2n*p*q,q*q+p*p)];
const phaseAdd=(a,b)=>[sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))];
const cp=(a,b)=>a.reduce((s,x,i)=>add(s,mul(x,b[i])),rat(0n));
let ctr={charts:0,active:0,isolated:0,zeroFactors:0,phase:0,linear:0,gram:0,residual:0};
for(let t=0;t<80;t++){
 let q=BigInt(35+t%11),p=ar(4,i=>cosSin(BigInt(1+(i*3+t*7)%6),q));
 let [a,b,c,d]=p,S=ar(6,i=>ar(6,j=>rat(i===j?1n:0n))),set=(i,j,x)=>S[i][j]=S[j][i]=x;
 set(0,1,rat(-1n));set(0,2,rat(-1n));set(0,3,rat(1n));set(0,4,phaseAdd(c,d)[0]);set(0,5,neg(d[0]));
 set(1,2,rat(1n));set(1,3,rat(-1n));set(1,4,b[0]);set(1,5,d[0]);
 set(2,3,neg(a[0]));set(2,4,phaseAdd(a,b)[0]);set(2,5,d[0]);
 set(3,4,neg(b[0]));set(3,5,phaseAdd(b,c)[0]);set(4,5,neg(c[0]));
 const z=rat(0n),u=[z,z,b[1],phaseAdd(a,b)[1],a[1],z],v=[c[1],z,z,z,d[1],phaseAdd(c,d)[1]],w=[z,z,z,c[1],phaseAdd(b,c)[1],b[1]];
 const pairs=[[0,1],[0,2],[1,3]],pv=pairs.map(e=>ar(6,i=>rat(BigInt(e.includes(i))))),rv=[...pv,[rat(4n),rat(1n),rat(3n),z,z,z],[rat(2n),rat(5n),z,rat(3n),z,z]];
 for(let x of [...rv,u,v,w]){assert(cp(x,S.map(r=>cp(r,x)))[0]===0n,"actual zero");ctr.zeroFactors++}
 for(let x of pv)for(let y of [u,v,w]){assert(cp(x,S.map(r=>cp(r,y)))[0]>0n,"pair triple");ctr.isolated++}
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){let x=[u,v,w][i],y=[u,v,w][j];assert(cp(x,S.map(r=>cp(r,y)))[0]>0n,"three isolated");ctr.isolated++}
 assert(cp(pv[1],S.map(r=>cp(r,pv[2])))[0]>0n,"A34 unique");ctr.isolated++;
 let sc=ar(6,i=>rat(BigInt(1+(i*5+t)%7),BigInt(1+(i*3+t*7)%5))),rescale=v=>v.map((x,i)=>mul(x,sc[i])),
  tr=[u,v,w].map(rescale),rr=rv.map(rescale);
 for(let mask=0;mask<8;mask++){
  let M=rr.map((v,i)=>({v,w:rat(BigInt((i*3+t)%5))}));
  let weights=tr.map((v,i)=>rat(BigInt(1+(t+i*7)%17),BigInt(1+(t*i)%5)));
  let actual=ar(3,i=>i).filter(i=>mask>>i&1).map(i=>({v:tr[i],w:weights[i]})),all=[...M,...actual],
      gram=arr=>ar(6,i=>ar(6,j=>arr.reduce((s,o)=>add(s,mul(o.w,mul(o.v[i],o.v[j]))),z)));
  let A=gram(all),B=[],C;
  let actU=A[2][4][0]>0n,actV=A[0][5][0]>0n,actW=A[3][5][0]>0n;
  assert(actU===!!(mask&1)&&actV===!!(mask&2)&&actW===!!(mask&4),"active");
  if(actV&&actW){
   let r=div(A[0][4],A[0][5]),s;
   let dd=sub(A[4][5],mul(A[5][5],r));
   assert(dd[0]>0n,"strict phase difference");ctr.phase++;
   if(actU){
    let q=div(A[2][3],A[2][4]),coef=sub(A[3][5],mul(q,dd));
    assert(coef[0]<0n,"strict mixed coefficient");ctr.linear++;
    s=div(sub(A[3][4],mul(q,sub(sub(A[4][4],mul(A[5][5],mul(r,r))),mul(dd,r)))),coef);
   }else s=div(A[3][4],A[3][5]);
   let ga=div(dd,sub(s,r)),al=sub(A[5][5],ga);
   B.push({w:al,v:[div(A[0][5],al),z,z,z,r,rat(1n)]},{w:ga,v:[z,z,z,div(A[3][5],ga),s,rat(1n)]});
  }else if(actV||actW){
   let al=A[5][5],i=actV?0:3;
   B.push({w:al,v:ar(6,j=>j===5?rat(1n):(j===i||j===4)?div(A[j][5],al):z)});
  }
  C=gram(B);
  if(actU){let be=sub(A[4][4],C[4][4]);B.push({w:be,v:[z,z,div(sub(A[2][4],C[2][4]),be),div(sub(A[3][4],C[3][4]),be),rat(1n),z]})}
  let K=gram(B),G=gram(actual),R=gram(M);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++){
   assert(eq(K[i][j],G[i][j]),"actual group");ctr.gram++;
   assert(eq(sub(A[i][j],K[i][j]),R[i][j]),"residual");ctr.residual++
  }
  ctr.active++;
 }
 ctr.charts++;
}
console.log("PASS",JSON.stringify(ctr));
