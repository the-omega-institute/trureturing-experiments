// Exact arithmetic replay, Node.js, no modules. All fraction arithmetic BigInt.
let g=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
const Q=(n,d=1n)=>{let z=g(n,d);if(d<0n)z=-z;return [n/z,d/z]};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>Q(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),inv=a=>Q(a[1],a[0]),le=(a,b)=>a[0]*b[1]<=b[0]*a[1],abs=a=>Q(a[0]<0n?-a[0]:a[0],a[1]);
const one=Q(1n),half=Q(1n,2n),zero=Q(0n),four=Q(4n);
let mu=[zero],lam=[zero],chainChecks=0;
for(let n=1;n<=256;n++){
 let ts=Array(n);ts[n-1]=Q(1n,3n);
 for(let i=n-2;i>=0;i--)ts[i]=inv(sub(four,ts[i+1]));
 let h=one,sum=zero;
 for(let t of ts){h=mul(h,t);sum=add(sum,h)}
 let M=mul(sub(one,ts[0]),half),L=mul(sub(Q(BigInt(n)),M),half);
 if(!le(sum,M)||!le(M,sum)||!le(M,half)||!le(sub(Q(BigInt(n),2n),Q(1n,4n)),L)||!le(L,Q(BigInt(n),2n)))throw Error("bad chain");
 mu.push(M);lam.push(L);chainChecks+=5
}
let face=0;
for(let a=0;a<16;a++)for(let b=0;b<16;b++)for(let c=0;c<16;c++){
 let ca=add(one,add(mu[a],mu[c])),cb=add(one,add(mu[a],mu[b])),cc=add(one,add(mu[b],mu[c]));
 let nu=mul(mul(ca,cb),inv(add(ca,add(cb,cc)))),w=add(lam[a],nu);
 if(!le(zero,nu)||!le(nu,Q(4n,3n))||!le(sub(Q(BigInt(a),2n),Q(1n,4n)),w)||!le(w,add(Q(BigInt(a),2n),Q(4n,3n))))throw Error("bad face");
 face++
}
let checks=0,rows=0,seed=98765n;
let rnd=n=>{seed=(seed*1103515245n+12345n)%2147483648n;return seed%n};
for(let n of [...Array.from({length:1901},(_,i)=>BigInt(i+100)),10n**6n,10n**12n]){
 let N=n**7n,qq=n*n,TV=Q(3n*qq+112n,4n*(N-8n));
 if(!le(TV,Q(2n,n**5n))||!le(mul(TV,Q(4n*qq)),Q(1n,4n*n))||!le(Q(1n,3n),Q(N-8n,N+qq+64n))||!le(Q(1n,2n*n),sub(Q(1n,n),add(Q(n-1n,4n*qq),mul(TV,Q(4n*qq))))))throw Error("bad corridor");
 checks+=4;
 for(let trial=0;trial<8;trial++){
  let S=Array(8).fill(0n);for(let i=0;i<8;i++)S[i]=rnd(qq/16n+1n);
  let w=S.map((s,i)=>add(Q(s+(i<2?N:0n),2n),Q(rnd(9n)-4n)));
  for(let i=0;i<8;i++)if(!le(one,w[i]))w[i]=one;
  let W=w.reduce(add,zero);
  let tv=mul(half,add(add(abs(sub(mul(w[0],inv(W)),half)),abs(sub(mul(w[1],inv(W)),half))),mul(w.slice(2).reduce(add,zero),inv(W))));
  if(!le(tv,TV))throw Error("bad row");
  rows++
 }
}
console.log({chainChecks,chains:256,face,corridorChecks:checks,rowChecks:rows,exact:"pass"});
