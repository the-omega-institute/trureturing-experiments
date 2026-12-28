'use strict';
const assert=require('node:assert/strict');
let C={localRings:0,localInvolutions:0,unitTwists:0,cocycleChecks:0,semilinearRoots:0,involutiveRoots:0,orderFourRoots:0,obstructedTwists:0,normImageChecks:0,coordinateRings:0,coordinateMultiplication:0,coefficientChecks:0,projectionChecks:0,transferChecks:0,adjunctionChecks:0,monicTransforms:0,exactNormProducts:0,unitSignLinks:0,multiplierTransportChecks:0,reciprocalSynthetic:0,affineSynthetic:0};
const mod=(x,M)=>(x%M+M)%M;
function pow(a,n,M){let z=1n;while(n){if(n%2n)z=z*a%M;a=a*a%M;n/=2n}return z}
function inv(a,M){let t=0n,n=1n,r=M,s=mod(a,M);while(s){let q=r/s;[t,n]=[n,t-q*n];[r,s]=[s,r-q*s]}assert.equal(r,1n);return mod(t,M)}
function bin(n,k){let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a}
const key=a=>a.join(',');
for(let [pn,d] of [[3,2],[3,3],[3,4],[5,2],[5,3],[7,2],[7,3]]){
 const p=BigInt(pn),one=Array.from({length:d},(_,i)=>i?0n:1n),t=Array.from({length:d},(_,i)=>i===1?1n:0n),negOne=one.map(x=>mod(-x,p));
 const mul=(a,b)=>Array.from({length:d},(_,i)=>mod(a.slice(0,i+1).reduce((s,x,j)=>s+x*b[i-j],0n),p));
 const add=(a,b)=>a.map((x,i)=>mod(x+b[i],p));const scale=(a,c)=>a.map(x=>mod(x*c,p));
 function P(a,j){let z=one;while(j--){z=mul(z,a)}return z}
 function decode(z){return Array.from({length:d},()=>{let r=BigInt(z%pn);z=Math.floor(z/pn);return r})}
 let units=[];for(let z=0;z<pn**d;z++){let x=decode(z);if(x[0])units.push(x)}
 let squareMap=new Map();for(let v of units){let s=key(mul(v,v));let a=squareMap.get(s)||[];a.push(v);squareMap.set(s,a)}
 function inverse(x){let y=scale(x,inv(x[0],p)),w=add(one,scale(y,-1n)),z=one,b=one;for(let k=1;k<d;k++){b=mul(b,w);z=add(z,b)}return scale(z,inv(x[0],p))}
 for(let a of [t,scale(t,-1n),Array.from({length:d},(_,i)=>i===0?0n:mod(BigInt((-1)**i),p))]){
   let powA=Array.from({length:d},(_,i)=>P(a,i)),sigma=x=>powA.reduce((z,v,i)=>add(z,scale(v,x[i])),Array(d).fill(0n));assert.equal(key(sigma(a)),key(t));
   // Reference balanced coefficient-top form; c_j=ℓ(σ(t^{d−1−j})).
   let c=Array.from({length:d},(_,j)=>sigma(P(t,d-1-j))[d-1]);assert.equal(key(mul(c,sigma(c))),key(one));
   let norms=new Set(units.map(v=>key(mul(v,sigma(v)))));
   for(let w of units){let fixed=key(w)===key(sigma(w)),square=pow(w[0],(p-1n)/2n,p)===1n;assert.equal(norms.has(key(w)),fixed&&square);C.normImageChecks++;
    let cw=mul(c,mul(sigma(w),inverse(w)));assert.equal(key(mul(cw,sigma(cw))),key(one));assert.equal(cw[0],c[0]);C.cocycleChecks++;C.unitTwists++;
    let roots=squareMap.get(key(cw))||[],ok=pow(cw[0],(p-1n)/2n,p)===1n;assert.equal(roots.length,ok?2:0);if(!ok)C.obstructedTwists++;
    for(let v of roots){let c2=mul(cw,mul(sigma(v),sigma(v)));assert.equal(key(c2),key(one));let order2=mul(v,sigma(v));assert.equal(key(order2),key(cw[0]===1n?one:negOne));C.semilinearRoots++;if(cw[0]===1n)C.involutiveRoots++;else C.orderFourRoots++}
   }C.localInvolutions++;
 }C.localRings++;
}
function addPoly(a,b,M){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>mod((a[i]||0n)+(b[i]||0n),M))}
function mulPoly(a,b,M){let z=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]=mod(z[i+j]+a[i]*b[j],M);return z}
for(let [pn,N] of [[3,1],[3,3],[3,9],[5,5],[7,7],[7,49]]){
 let p=BigInt(pn),K=5,M=p**BigInt(K),u=1n+p,ui=inv(u,M),w=pow(u,BigInt(N),M);
 function ring(N,w){const one=Array.from({length:N},(_,i)=>i?0n:1n),Y=Array.from({length:N},(_,i)=>i===1?1n:0n);if(N===1)Y[0]=w;
  const vec=(i,c=1n)=>Array.from({length:N},(_,j)=>j===i?mod(c,M):0n);
  const add=(a,b)=>a.map((x,i)=>mod(x+b[i],M));
  const scale=(a,c)=>a.map(x=>mod(x*c,M));
  function mul(a,b){let z=Array(N).fill(0n);for(let i=0;i<N;i++)for(let j=0;j<N;j++){let k=i+j;z[k%N]=mod(z[k%N]+a[i]*b[j]*(k>=N?w:1n),M)}return z}
  function P(a,j){let z=one;while(j){if(j%2)z=mul(z,a);a=mul(a,a);j=Math.floor(j/2)}return z}
  function ev(f){let T=add(Y,scale(one,-1n)),z=vec(0,0n);for(let i=f.length-1;i>=0;i--)z=add(mul(z,T),vec(0,f[i]));return z}
  return {N,w,one,Y,vec,add,scale,mul,P,ev}}
 const S=ring(N,1n),A=ring(N,w);
 function phi(a){let z=A.vec(0,a[0]);for(let i=1;i<N;i++)z[N-i]=mod(a[i]*pow(ui,BigInt(N-i),M),M);return z}
 function psi(a){let z=S.vec(0,a[0]);for(let i=1;i<N;i++)z[N-i]=mod(a[i]*pow(u,BigInt(i),M),M);return z}
 for(let i=0;i<N;i++){assert.equal(key(psi(phi(S.vec(i)))),key(S.vec(i)));assert.equal(phi(S.vec(i))[0],S.vec(i)[0]);C.coefficientChecks++;for(let j=0;j<N;j++){assert.equal(key(phi(S.mul(S.vec(i),S.vec(j)))),key(A.mul(phi(S.vec(i)),phi(S.vec(j)))));C.coordinateMultiplication++}}
 if(N>1){
  const h=N/pn,wL=pow(u,BigInt(h),M),SL=ring(h,1n),AL=ring(h,wL);
  function proj(a,R){let z=Array(h).fill(0n);for(let i=0;i<N;i++)z[i%h]=mod(z[i%h]+a[i]*pow(R.w===1n?1n:wL,BigInt(Math.floor(i/h)),M),M);return z}
  function phiL(a){let z=SL.vec(0,a[0]);for(let i=1;i<h;i++)z[h-i]=mod(a[i]*pow(ui,BigInt(h-i),M),M);return z}
  let Q=S.vec(0,0n),Qu=A.vec(0,0n);for(let j=0;j<pn;j++){Q=S.add(Q,S.vec(j*h));Qu=A.add(Qu,A.vec((pn-1-j)*h,pow(u,BigInt(j*h),M)))}
  let shift= A.vec(h,pow(ui,BigInt(N),M)); // Z^{-(p-1)h}=Z^h/u^N
  assert.equal(key(phi(Q)),key(A.mul(shift,Qu)));C.transferChecks++;
  for(let i=0;i<N;i++){assert.equal(key(proj(phi(S.vec(i)),A)),key(phiL(proj(S.vec(i),S))));C.projectionChecks++}
  for(let j=0;j<h;j++){let yl=SL.vec(j),zy=phiL(yl),lift=Array.from({length:N},(_,i)=>yl[i]||0n),zl=Array.from({length:N},(_,i)=>zy[i]||0n);
   let transfer=S.mul(Q,lift),transferU=A.mul(A.mul(shift,Qu),zl);assert.equal(key(phi(transfer)),key(transferU));C.transferChecks++;
   for(let i=0;i<N;i++){let x=S.vec(i);assert.equal(A.mul(phi(x),transferU)[0],AL.mul(proj(phi(x),A),zy)[0]);C.adjunctionChecks++}
  }
 }
 function trans(P){let l=P.length-1,R=Array(l+1).fill(0n);
  // P(u/Y-1) multiplied by Y^l: Σ P_i (u−Y)^i Y^{l−i}; then Y=1+T.
  for(let i=0;i<=l;i++)for(let j=0;j<=i;j++){let c=P[i]*bin(i,j)*pow(u,BigInt(i-j),M)*BigInt((-1)**j),e=l-i+j;for(let k=0;k<=e;k++)R[k]=mod(R[k]+c*bin(e,k),M)}
  let Aminus=mod(P.reduce((s,x,i)=>s+x*BigInt((-1)**i),0n),M);assert.equal(R[l],Aminus);return R.map(x=>mod(x*inv(Aminus,M),M))
 }
 for(let l=1;l<=8;l++)for(let d=1;d<=3;d++){
  let PA=Array.from({length:l+1},(_,i)=>i===l?1n:mod(p*BigInt(i*d+1),M)),PF=trans(PA);assert.equal(key(trans(PF)),key(PA));C.monicTransforms++;
  let PAminus=mod(PA.reduce((s,x,i)=>s+x*BigInt((-1)**i),0n),M),PFminus=mod(PF.reduce((s,x,i)=>s+x*BigInt((-1)**i),0n),M);
  assert.equal(mod(PAminus*PFminus,M),pow(u,BigInt(l),M));C.exactNormProducts++;
  assert.equal(key(A.mul(phi(S.ev(PF)),A.scale(A.P(A.Y,l),mod(PAminus*pow(ui,BigInt(l),M),M)))),key(A.ev(PA)));C.multiplierTransportChecks++;
  for(let v0 of [1n,2n,4n]){let U=mod(v0*PAminus,M);assert.equal(mod(U,p),mod(v0*BigInt((-1)**l),p));C.unitSignLinks++}
 }C.coordinateRings++;
}
// Two exact quadratic models over Z/p^K for reciprocal/affine involutions.
for(let pn of [3,7,11]){let p=BigInt(pn),u=1n+p,M=p**6n;for(let kind of ['reciprocal','affine']){
  let k=kind==='reciprocal'?2n*p:0n,l=kind==='reciprocal'?2n*p:p;
  const add=(a,b)=>a.map((x,i)=>mod(x+b[i],M)),scale=(a,c)=>a.map(x=>mod(x*c,M)),mul=(a,b)=>[mod(a[0]*b[0]-l*a[1]*b[1],M),mod(a[0]*b[1]+a[1]*b[0]-k*a[1]*b[1],M)];
  let one=[1n,0n],T=[0n,1n],Y=add(one,T),st=kind==='reciprocal'?[mod(-k,M),M-1n]:[0n,M-1n],sig=a=>add([a[0],0n],scale(st,a[1]));assert.equal(key(sig(sig(T))),key(T));
  let SY=sig(Y);assert.equal(key(mul(Y,SY)),key(kind==='reciprocal'?one:[u,0n]));
  if(kind==='reciprocal'){let c=mul(Y,Y),v=Y;assert.equal(key(mul(c,mul(sig(v),sig(v)))),key(one));assert.equal(key(mul(v,sig(v))),key(one));C.reciprocalSynthetic++}else C.affineSynthetic++;
 }}
console.log(JSON.stringify(C));
