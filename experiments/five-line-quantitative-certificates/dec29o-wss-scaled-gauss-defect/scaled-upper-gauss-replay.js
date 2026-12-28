'use strict';
const assert=require('node:assert/strict');
const oldCounters={factors:0,rootGradeChecks:0,resonantContacts:0,mixedTowers:0,incrementChecks:0,depthCertificates:0,degreeCertificates:0,unramifiedBoundaryProfiles:0,unramifiedRootDistances:0,powerBasisChecks:0};
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a}
function vp(x,p){if(!x)return Infinity;let v=0;while(x%p===0n){x/=p;v++}return v}
function bin(n,k){let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z}
function det(A){let n=A.length,prev=1n,sg=1n;for(let i=0;i<n-1;i++){let r=i;while(r<n&&!A[r][i])r++;if(r===n)return 0n;if(r!==i){[A[i],A[r]]=[A[r],A[i]];sg=-sg}let x=A[i][i];for(let j=i+1;j<n;j++){for(let k=i+1;k<n;k++)A[j][k]=(A[j][k]*x-A[j][i]*A[i][k])/prev;A[j][i]=0n}prev=x}return sg*A[n-1][n-1]}
function makeRing(P){let d=P.length-1;const vec=a=>Array.from({length:d},(_,i)=>BigInt(a[i]||0)),one=vec([1]),T=d===1?vec([-P[0]]):vec([0,1]);
 const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]);
 function mul(a,b){const c=Array(2*d-1).fill(0n);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[i+j]+=a[i]*b[j];for(let i=2*d-2;i>=d;i--)for(let j=0;j<d;j++)c[i-d+j]-=c[i]*P[j];return c.slice(0,d)}
 function pow(a,n){let z=one;while(n){if(n%2)z=mul(z,a);a=mul(a,a);n=Math.floor(n/2)}return z}
 function norm(a){let cols=[],x=a;for(let i=0;i<d;i++){cols.push(x);x=mul(x,T)}return det(Array.from({length:d},(_,i)=>cols.map(c=>c[i])))}
 return {d,vec,one,T,add,sub,mul,pow,norm}}
function Q(p,j){const h=p**(j-1),d=(p-1)*h;return Array.from({length:d+1},(_,i)=>Array.from({length:p},(_,r)=>r*h<i?0n:bin(r*h,i)).reduce((a,b)=>a+b,0n))}



const C={rings:0,profiles:0,scaledPhases:0,quadraticElements:0,evenPhases:0,oddPhases:0,trivialScales:0,scaledLeadingSigns:0,exactCyclotomicSums:0};
const mod=(x,M)=>(x%M+M)%M;
function inv(a,M){let t=0n,n=1n,r=M,s=mod(a,M);while(s){let q=r/s;[t,n]=[n,t-q*n];[r,s]=[s,r-q*s]}assert.equal(r,1n);return mod(t,M)}
function omega(N){return Array.from({length:N+1},(_,i)=>i?bin(N,i):0n)}
function evaluate(P,R){let z=R.vec([]);for(let i=P.length-1;i>=0;i--)z=R.add(R.mul(z,R.T),R.vec([P[i]]));return z}
for(let [pn,j,maxM] of [[3,1,8],[3,2,7],[3,3,4],[7,1,4],[11,1,3]]){
 let p=BigInt(pn),N=pn**j,h=N/pn,H=N-h,O=makeRing(Q(pn,j)),alpha=O.T,w=evaluate(omega(h),O),Qp=Q(pn,j);
 const ram=m=>m%N===0?H:m%h===0?-h:0;
 const moments=Array.from({length:H},(_,i)=>Array.from({length:i+1},(_,k)=>BigInt((-1)**(i-k)*ram(k))*bin(i,k)).reduce((a,b)=>a+b,0n));
 const trace=v=>v.reduce((s,c,i)=>s+c*moments[i],0n);
 let ainv=O.vec(Qp.slice(1).map(x=>-x));assert.equal(O.mul(alpha,ainv).join(','),O.vec([p]).join(','));
 for(let m=1;m<=maxM;m++)for(let unit of [1n,2n,-1n]){
  let M=m+h,K=j+M,den=p**BigInt(K),coef=O.mul(O.mul(w,w),O.pow(ainv,M));C.profiles++;
  for(let k=0;k<=Math.ceil(m/H);k++){
   let mk=Math.max(0,m-k*H),cc=coef.map(x=>x*p**BigInt(k));C.scaledPhases++;
   if(mk===0){assert.ok(O.vec(cc).every((_,i)=>trace(O.mul(cc,O.pow(alpha,i)))%den===0n));C.trivialScales++;continue}
   let s=Math.ceil(mk/H),modulus=pn**s,modB=BigInt(modulus),drop=p**BigInt(K-s);
   function phase(v){let num=trace(O.mul(cc,O.mul(v,v)));assert.equal(num%drop,0n);return Number(mod(num/drop*inv(2n*unit,modB),modB))}
   const vals=Array(modulus).fill(0n),basis=Array.from({length:mk},(_,i)=>O.pow(alpha,i));
   function rec(i,x){if(i===mk){vals[phase(x)]++;C.quadraticElements++;return}let y=x;for(let d=0;d<pn;d++){rec(i+1,y);y=O.add(y,basis[i])}}
   rec(0,O.vec([]));
   const kn=trace(O.mul(cc,O.pow(alpha,mk-1)));assert.equal(kn%(den/p),0n);
   const kap=mod(kn/(den/p)*inv(unit,p),p);assert.equal(kap,mod(BigInt((-1)**(k+1))*inv(unit,p),p));C.scaledLeadingSigns++;
   let want=Array(modulus).fill(0n);
   if(mk%2===0){want[0]=p**BigInt(mk/2);C.evenPhases++}
   else{let c=mod(kap*inv(2n,p),p),amp=p**BigInt((mk-1)/2);for(let x=0;x<pn;x++)want[Number(mod(c*BigInt(x*x),p))*(modulus/pn)]+=amp;C.oddPhases++}
   const hh=modulus/pn;for(let i=0;i<(pn-1)*hh;i++)assert.equal(vals[i]-vals[i%hh+(pn-1)*hh],want[i]-want[i%hh+(pn-1)*hh]);C.exactCyclotomicSums++;
  }
 }C.rings++;
}
console.log(JSON.stringify(C));
