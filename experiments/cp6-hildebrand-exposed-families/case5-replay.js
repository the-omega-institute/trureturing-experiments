// BigInt rational controls for the literal Case2/3 phase and moment reconstructions.
"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)},ar=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const rat=(x,y=1n)=>{assert(y!==0n,"den");if(y<0n){x=-x;y=-y}let g=gcd(x,y);return[x/g,y/g]};
const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const cosSin=(p,q)=>[rat(q*q-p*p,q*q+p*p),rat(2n*p*q,q*q+p*p)];
const phaseAdd=(a,b)=>[sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))];
const cp=(a,b)=>a.reduce((s,x,i)=>add(s,mul(x,b[i])),rat(0n));
let ctr={charts:0,active:0,isolated:0,zeroFactors:0,linear:0,strict:0,gram:0,residual:0};
for(let t=0;t<60;t++){
 let den=BigInt(42+t%11),a=cosSin(BigInt(1+t%4),den),b=cosSin(BigInt(1+(t*5)%4),den),c=cosSin(2n,den),d=cosSin(5n,den),e=cosSin(BigInt(1+(t*3)%4),den);
 let S=ar(6,i=>ar(6,j=>rat(i===j?1n:0n))),set=(i,j,x)=>S[i][j]=S[j][i]=x,z=rat(0n);
 set(0,1,rat(-1n));set(0,2,rat(-1n));set(0,3,phaseAdd(b,e)[0]);set(0,4,neg(e[0]));set(0,5,c[0]);
 set(1,2,rat(1n));set(1,3,phaseAdd(a,d)[0]);set(1,4,e[0]);set(1,5,neg(d[0]));
 set(2,3,phaseAdd(a,c)[0]);set(2,4,e[0]);set(2,5,neg(c[0]));
 set(3,4,neg(b[0]));set(3,5,neg(a[0]));set(4,5,phaseAdd(a,b)[0]);
 let u=[b[1],z,z,e[1],phaseAdd(b,e)[1],z],
 v=[z,a[1],z,d[1],z,phaseAdd(a,d)[1]],
 w=[z,z,a[1],c[1],z,phaseAdd(a,c)[1]],
 core=[z,z,z,phaseAdd(a,b)[1],a[1],b[1]];
 let triple=[u,v,w,core],pv=[[rat(1n),rat(1n),z,z,z,z],[rat(1n),z,rat(1n),z,z,z]],rr0=[...pv,[rat(5n),rat(2n),rat(3n),z,z,z]];
 for(let x of [...triple,...rr0]){assert(cp(x,S.map(r=>cp(r,x)))[0]===0n,"actual zeros");ctr.zeroFactors++}
 for(let p of pv)for(let x of triple){assert(cp(p,S.map(r=>cp(r,x)))[0]>0n,"pair-triple");ctr.isolated++}
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){assert(cp(triple[i],S.map(r=>cp(r,triple[j])))[0]>0n,"isolated triples");ctr.isolated++}
 let sc=ar(6,i=>rat(BigInt(1+(i*5+t)%7),BigInt(1+(i*3+t*7)%5))),rescale=v=>v.map((x,i)=>mul(x,sc[i])),
 tr=triple.map(rescale),rr=rr0.map(rescale);
 for(let mask=0;mask<16;mask++){
  let M=rr.map((v,i)=>({v,w:rat(BigInt((i*3+t)%5))}));
  let weights=tr.map((v,i)=>rat(BigInt(1+(t+i*7)%17),BigInt(1+(t*i)%5)));
  let actual=ar(4,i=>i).filter(i=>mask>>i&1).map(i=>({v:tr[i],w:weights[i]})),all=[...M,...actual],
      gram=arr=>ar(6,i=>ar(6,j=>arr.reduce((s,o)=>add(s,mul(o.w,mul(o.v[i],o.v[j]))),z)));
  let A=gram(all),r=A[0][3][0]?div(A[0][4],A[0][3]):null,J=[1,2].filter(i=>A[i][3][0]),ss=J.map(i=>div(A[i][5],A[i][3])),cc=A[4][5],ga=z,x=z,y=z,al=z;
  if(cc[0]){
   if(r&&J.length){
    let k=div(sub(A[4][4],mul(r,A[3][4])),cc),s1=ss[0],s2=ss[ss.length-1],P=mul(s1,s2),Q=add(s1,s2);
    for(let si of ss){assert(add(r,mul(si,k))[0]<0n,"strict root collision avoided");ctr.strict++}
    let E=add(sub(A[5][5],mul(Q,A[3][5])),mul(P,sub(A[3][3],div(A[3][4],r))));
    let coef=sub(mul(E,k),cc);
    assert(coef[0]!==0n,"linear coefficient");
    y=div(sub(neg(mul(cc,add(Q,div(mul(P,k),r)))),mul(E,r)),coef);
    x=add(r,mul(k,y));ga=div(cc,mul(x,y));ctr.linear++;
   }else if(!r){x=div(A[4][4],A[3][4]);ga=div(mul(A[3][4],A[3][4]),A[4][4]);y=div(cc,A[3][4])}
   else{y=div(A[5][5],A[3][5]);ga=div(mul(A[3][5],A[3][5]),A[5][5]);x=div(cc,A[3][5])}
  }
  let B=[];
  if(cc[0])B.push({w:ga,v:[z,z,z,rat(1n),x,y]});
  if(r){al=div(sub(A[3][4],mul(ga,x)),r);B.push({w:al,v:[div(A[0][3],al),z,z,rat(1n),r,z]})}
  let total=sub(sub(A[3][3],al),ga),one=sub(A[3][5],mul(ga,y)),be=[];
  if(J.length===1)be=[total];
  if(J.length===2){let b0=div(sub(one,mul(total,ss[1])),sub(ss[0],ss[1]));be=[b0,sub(total,b0)]}
  J.forEach((i,j)=>B.push({w:be[j],v:ar(6,l=>l===i?div(A[i][3],be[j]):l===3?rat(1n):l===5?ss[j]:z)}));
  let K=gram(B),G=gram(actual),R=gram(M);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++){assert(eq(K[i][j],G[i][j]),"actual group");ctr.gram++;assert(eq(sub(A[i][j],K[i][j]),R[i][j]),"residual");ctr.residual++}
  ctr.active++;
 }
 ctr.charts++;
}
console.log("PASS",JSON.stringify(ctr));
