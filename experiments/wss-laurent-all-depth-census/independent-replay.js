// Exact conditional all-depth arithmetic replay, independent binomial H expansion.
// BigInt binomial Q inputs, modular Number coefficient products < 243^2 in these panels.
const assert=(b,m)=>{if(!b)throw Error(m)},mod=(x,n)=>(x%n+n)%n;
let seed=361;function rnd(n){seed=(1664525*seed+1013904223)>>>0;return seed%n}
function Qstar(p,h,M){let w=(p-1)*h,A=Array(w+1).fill(0);for(let j=0;j<p;j++){
 let n=h*j,off=w-n,c=1n;for(let k=0;k<=n;k++){A[off+k]=mod(A[off+k]+Number(c%BigInt(M)),M);c=c*BigInt(n-k)/BigInt(k+1)}
}A[0]--;return A}
function sparse(A){return A.flatMap((x,i)=>x?[[i,x]]:[])}
function conv(A,B,M){let C=Array(A.length+B.length-1).fill(0),a=sparse(A),b=sparse(B);for(let[i,x]of a)for(let[j,y]of b)C[i+j]=mod(C[i+j]+x*y,M);return C}
function vpad(x,p){let v=0;while(x%p===0){v++;x/=p}return [v,x]}
function inv(a,M){for(let x=1;x<M;x++)if(mod(a*x,M)===1)return x;throw Error('inverse')}
function binom(n,k){let c=1;for(let j=1;j<=k;j++)c=c*(n-j+1)/j;return c}
let nonlin3=0,terms=0;
function H(A,V,p,r,z){
 const M=p**z,AA=A.map(x=>mod(x,M)),VV=V.map(x=>mod(x,M)),W=V.length-1;
 let P=[ [1] ],U=[ [1] ];for(let j=1;j<z;j++)P.push(conv(P[j-1],AA,M));
 let Y=Array(z*W+1).fill(0);
 for(let k=1;k<=z;k++){
  let [v,u]=vpad(k,p),e=(r+1)*(k-1)-v;if(e>=z)continue;
  while(U.length<=k)U.push(conv(U.at(-1),VV,M));
  let c=mod((k%2?1:-1)*p**e*inv(u,M),M);
  for(let l=0;l<z-e;l++){
   let t=mod(c*(l%2?-1:1)*binom(k+l-1,l),M);
   let C=conv(U[k],P[l],M);if(k===3&&C.some(x=>mod(t*x,M)!==0))nonlin3++;
   if(C.some(x=>mod(t*x,M)!==0))terms++;
   for(let i=0;i<C.length;i++){if(i>=Y.length){assert(mod(t*C[i],M)===0,'degree bound');continue}Y[i]=mod(Y[i]+t*C[i],M)}
  }
 }
 return Y
}
function chain(H,i,p,M){let a=0;for(let j=i;j<H.length;j*=p)a+=H[j];return mod(a,M)}
function row(H,i,M){let a=0;for(let j=i;j<H.length;j+=i)a+=H[j];return mod(a,M)}
let digits=0,chainChecks=0,fullRows=0,forced=0,tailChecks=0,good=0,bad=0,coeffSupport=0;
for(let [p,s,r,d]of [[3,5,1,4],[3,6,1,5],[3,6,2,4]]){
 let h=p**s,w=(p-1)*h,A=Qstar(p,h,p**d);
 for(let b=1;b<d;b++)for(let i=1;i<=w;i++){if(Math.floor(A[i]/p**b)%p!==0)assert(i%p**(s-b)===0,'A digit support');coeffSupport++}
 function build(depth,forceBad=false){let V=Array(w+1).fill(0),D=[];
  for(let j=0;j<depth;j++){
   let a=depth-1-j,S=p**a,M=p**(j+1),pp=p**j,Y=H(A,V,p,r,j+1),digit=Array(w+1).fill(0);
   // Free coordinates on multiples of p after compression; top unit first.
   for(let i=p*S;i<=w;i+=p*S)digit[i]=rnd(p);
   if(j===0){digit[w]=1+rnd(p-1);if(forceBad)digit[p*S]=1}
   for(let i=1;i<=w/S;i++)if(i%p!==0){let c=chain(Y,i,p,M);assert(c%pp===0,'prefix chain valuation');let z=0;for(let k=p*S*i;k<=w;k*=p)z+=digit[k];digit[S*i]=mod(-c/pp-z,p)}
   for(let i=1;i<=w;i++)V[i]+=pp*digit[i];D.push(digit);digits++;
   Y=H(A,V,p,r,j+1);for(let i=1;i< h*p;i++)if(i%p!==0){assert(chain(Y,i,p,M)===0,'all chains');chainChecks++}
  }return {V,D}
 }
 for(let rep=0;rep<2;rep++){
  let z=build(d);let Y=H(A,z.V,p,r,d);for(let i=1;i<p*h;i++)if(i%p!==0){assert(row(Y,i,p**d)===0,'good full row');fullRows++}good++;
  // Depth d-1 gives actual canonical digits with a guaranteed first digit violating new support.
  let b=build(d-1,true);assert(b.D[0][p**(d-2)]!==0,'bad first support');
  for(let j=1;j<=d-2;j++){
   let a=d-2-j,S=p**a,shift=w/(p*S);
   for(let i=shift+1;i<=w/S;i++)if(i%p!==0){
    let k=(i-shift)*p*S,expected=b.D[j-1][k]||0;
    assert(b.D[j][i*S]===expected,'tail relation');tailChecks++;
   }
  }
  let Yb=H(A,b.V,p,r,d),fail=false;for(let i=w+1;i<p*h;i++)if(i%p!==0){
   let exp=mod(-(p**(d-1))*(b.D[d-2][i-w]||0),p**d),got=row(Yb,i,p**d);assert(got===exp,'high necessity');if(got!==0)fail=true;forced++
  }assert(fail,'bad cannot lift');bad++
 }
}
console.log(JSON.stringify({digits,chainChecks,fullRows,forced,tailChecks,good,bad,coeffSupport,nonlin3,terms}));