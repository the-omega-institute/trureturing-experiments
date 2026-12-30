// BigInt rational controls for the literal Case2/3 phase and moment reconstructions.
"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)},ar=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const rat=(x,y=1n)=>{assert(y!==0n,"den");if(y<0n){x=-x;y=-y}let g=gcd(x,y);return[x/g,y/g]};
const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const cosSin=(p,q)=>[rat(q*q-p*p,q*q+p*p),rat(2n*p*q,q*q+p*p)];
const phaseAdd=(a,b)=>[sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))];
const cp=(a,b)=>a.reduce((s,x,i)=>add(s,mul(x,b[i])),rat(0n));
let ctr={charts:0,active:0,isolated:0,zeroFactors:0,strictMoment:0,gram:0,residual:0};
for(let t=0;t<70;t++){
 let q=BigInt(58+t%7),a=cosSin(BigInt(1+t%2),q),b=cosSin(BigInt(2+t%4),q),c=cosSin(BigInt(1+(t*5)%2),q),d=cosSin(BigInt(12+t%4),q),e=cosSin(BigInt(1+(t*3)%2),q),z=rat(0n);
 let S=ar(6,i=>ar(6,j=>rat(i===j?1n:0n))),set=(i,j,x)=>S[i][j]=S[j][i]=x;
 set(0,1,rat(-1n));set(0,2,rat(-1n));set(1,2,rat(1n));
 set(0,3,b[0]);set(0,4,a[0]);set(0,5,e[0]);
 set(1,3,neg(b[0]));set(1,4,phaseAdd(b,c)[0]);set(1,5,phaseAdd(b,d)[0]);
 set(2,3,phaseAdd(a,c)[0]);set(2,4,neg(a[0]));set(2,5,neg(e[0]));
 set(3,4,neg(c[0]));set(3,5,neg(d[0]));set(4,5,phaseAdd(a,e)[0]);
 assert(sub(phaseAdd(phaseAdd(a,c),e)[0],d[0])[0]>0n,"actual angle inequality");
 let U=[z,c[1],z,phaseAdd(b,c)[1],b[1],z],
 V=[z,z,c[1],a[1],phaseAdd(a,c)[1],z],
 W=[z,d[1],z,phaseAdd(b,d)[1],z,b[1]],
 Z=[z,z,phaseAdd(a,e)[1],z,e[1],a[1]],
 p=[rat(1n),rat(1n),z,z,z,z],r=[rat(1n),z,rat(1n),z,z,z],
 pr=[rat(5n),rat(2n),rat(3n),z,z,z],
 mix=Z.map((x,i)=>add(mul(rat(2n),x),r[i])),tr=[U,V,W,Z];
 for(let v of [...tr,p,r,pr,mix]){assert(cp(v,S.map(row=>cp(row,v)))[0]===0n,"actual zero");ctr.zeroFactors++}
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){assert(cp(tr[i],S.map(row=>cp(row,tr[j])))[0]>0n,"triple incompatible");ctr.isolated++}
 for(let i=0;i<4;i++){assert(cp(p,S.map(row=>cp(row,tr[i])))[0]>0n,"p12 incompatible");ctr.isolated++}
 for(let i=0;i<3;i++){assert(cp(r,S.map(row=>cp(row,tr[i])))[0]>0n,"p13 incompatible");ctr.isolated++}
 assert(cp(r,S.map(row=>cp(row,Z)))[0]===0n,"actual mixed");
 let sc=ar(6,i=>rat(BigInt(1+(i*5+t)%7),BigInt(1+(i*3+t*7)%5))),rescale=v=>v.map((x,i)=>mul(x,sc[i])),
 pure=[U,V,W].map(rescale),remaining=[p,r,pr,mix,Z].map(rescale);
 for(let mask=0;mask<8;mask++){
  let M=remaining.map((v,i)=>({v,w:rat(BigInt(i===3?1+(t%3):((i*3+t)%5)))}));
  let weights=pure.map((v,i)=>rat(BigInt(1+(t+i*7)%17),BigInt(1+(t*i)%5)));
  let actual=ar(3,i=>i).filter(i=>mask>>i&1).map(i=>({v:pure[i],w:weights[i]})),all=[...M,...actual],
   gram=arr=>ar(6,i=>ar(6,j=>arr.reduce((s,o)=>add(s,mul(o.w,mul(o.v[i],o.v[j]))),z)));
  let A=gram(all),x=div(A[0][4],A[0][5]),ga=div(A[4][5],x),de=sub(A[5][5],ga),B=[];
  if(de[0])B.push({w:de,v:[z,div(A[1][5],de),z,div(A[3][5],de),z,rat(1n)]});
  let BW=gram(B),Ap=ar(6,i=>ar(6,j=>sub(A[i][j],BW[i][j]))),M0=Ap[3][3],M1=Ap[3][4],M2=sub(Ap[4][4],mul(ga,mul(x,x)));
  let actU=Ap[1][3][0]>0n,actV=Ap[2][3][0]>0n;
  if(actU&&actV){
   let r=div(Ap[1][4],Ap[1][3]),D=sub(M1,mul(r,M0));assert(D[0]>0n,"strict phase");ctr.strictMoment++;
   let s=div(sub(M2,mul(r,M1)),D),be=div(D,sub(s,r)),al=sub(M0,be);
   B.push({w:al,v:[z,div(Ap[1][3],al),z,rat(1n),r,z]},{w:be,v:[z,z,div(Ap[2][3],be),rat(1n),s,z]});
  }else if(actU||actV){let i=actU?1:2;B.push({w:M0,v:ar(6,j=>j===i?div(Ap[i][3],M0):j===3?rat(1n):j===4?div(M1,M0):z)})}
  let K=gram(B),G=gram(actual),R=gram(M);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++){assert(eq(K[i][j],G[i][j]),"actual group");ctr.gram++;assert(eq(sub(A[i][j],K[i][j]),R[i][j]),"residual");ctr.residual++}
  ctr.active++;
 }
 ctr.charts++;
}
console.log("PASS",JSON.stringify(ctr));
