'use strict';
const assert=require('node:assert/strict');
const C={factors:0,rootGradeChecks:0,resonantContacts:0,mixedTowers:0,incrementChecks:0,depthCertificates:0,degreeCertificates:0,unramifiedBoundaryProfiles:0,unramifiedRootDistances:0,powerBasisChecks:0};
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


const mod=(x,M)=>(x%M+M)%M;
function inv(a,M){let t=0n,n=1n,r=M,s=mod(a,M);while(s){let q=r/s;[t,n]=[n,t-q*n];[r,s]=[s,r-q*s]}assert.equal(r,1n);return mod(t,M)}
function smith(A,p,K){let M=p**BigInt(K),n=A.length;A=A.map(a=>a.map(x=>mod(x,M)));let ans=[];
 for(let i=0;i<n;i++){let v=Infinity,r=i,c=i;for(let j=i;j<n;j++)for(let k=i;k<n;k++){let z=vp(A[j][k],p);if(z<v){v=z;r=j;c=k}}assert.ok(v<K);ans.push(v);[A[i],A[r]]=[A[r],A[i]];for(let j=0;j<n;j++)[A[j][i],A[j][c]]=[A[j][c],A[j][i]];
  let q=p**BigInt(v),MM=M/q,iv=inv(A[i][i]/q,MM);
  for(let j=i+1;j<n;j++){assert.equal(A[j][i]%q,0n);let m=mod((A[j][i]/q)*iv,MM);for(let k=i+1;k<n;k++)A[j][k]=mod(A[j][k]-m*A[i][k],M);A[j][i]=0n}
 }return ans}

const counts={ringPanels:0,gradedRelationChecks:0,crtCompatibilityChecks:0,profiles:0,smithVectors:0,cumulativeQuotients:0,below:0,above:0,equal:0,equalResidueRanks:0,homogeneous:0,weightedRegular:0,weightedSingular:0,gradedShapeChecks:0};
function addPoly(a,b){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n))}
function scalePoly(a,b){return a.map(x=>x*b)}
function mulPoly(a,b){let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c}
function mono(i,c=1n){return Array.from({length:i+1},(_,j)=>j===i?c:0n)}
function evaluate(P,R){let x=R.vec([]);for(let i=P.length-1;i>=0;i--)x=R.add(R.mul(x,R.T),R.vec([P[i]]));return x}
function omega(N){return Array.from({length:N+1},(_,i)=>i===0?0n:bin(N,i))}
function ord(a,p){let i=a.findIndex(x=>mod(x,p)!==0n);return i===-1?a.length:i}
for(let [pn,j] of [[3,1],[3,2],[3,3],[7,1],[7,2],[11,1]]){
 const p=BigInt(pn),N=pn**j,h=N/pn,H=N-h,R=makeRing(omega(N)),L=makeRing(omega(h)),O=makeRing(Q(pn,j));
 // Literal initial symbols of the three defining relations.
 let w=omega(N),wl=omega(h),q=Q(pn,j);
 assert.deepEqual(w.map((c,i)=>H*vp(c,p)+i===N?i:null).filter(x=>x!==null),[h,N]);
 assert.deepEqual(wl.map((c,i)=>H*vp(c,p)+i===h?i:null).filter(x=>x!==null),[h]);
 assert.deepEqual(q.map((c,i)=>H*vp(c,p)+i===H?i:null).filter(x=>x!==null),[0,H]);
 assert.equal(mod(w[h]/p,p),1n);counts.gradedRelationChecks+=3;
 for(let z=0;z<3;z++)for(let i=0;i<h;i++){let X=mono(i,BigInt(z+1)),Y=addPoly(X,mono(h+z,1n));let f=addPoly(Y,scalePoly(q,BigInt(z+2)));let l=evaluate(f,L),u=evaluate(f,O);for(let t=0;t<h;t++)assert.equal(mod(l[t],p),mod(u[t],p));counts.crtCompatibilityChecks++}
 for(let a=1;a<=3;a++){
  let U=[1n,2n],pa=p**BigInt(a),Pset=[];
  let Ms=new Set([h,h+1,a*H-h,a*H-1,a*H+1,a*H+h,a*H+H-1,a*H+H,a*H+2*H-1]);
  for(let M of Ms)if(M>=h&&M!==a*H)Pset.push({P:addPoly(scalePoly(mulPoly(q,U),p**BigInt(a-1)),mulPoly(wl,mono(M-h))),want:M});
  for(let s=0;s<=h;s++){let c=s===0?BigInt((-1)**a):1n;Pset.push({P:addPoly(scalePoly(U,pa),mulPoly(wl,mono(a*H-h+s,c))),want:a*H,s})}
  for(let s of [0,Math.max(0,h-1),h]){let B=mono(s,s===0?2n:1n);Pset.push({P:addPoly(scalePoly(U,pa),scalePoly(mulPoly(mono(H),B),p**BigInt(a-1))),weighted:'regular'});}
  Pset.push({P:addPoly(scalePoly(U,pa),scalePoly(mono(H),p**BigInt(a-1))),weighted:'singular'});
  for(let f of Pset){let {P}=f,l=evaluate(P,L),v=evaluate(P,O),full=evaluate(P,R);
   assert.ok(l.every(x=>x%pa===0n));assert.equal(mod(l[0]/pa,p),1n);
   let M=Math.min(...v.map((x,i)=>H*vp(x,p)+i));assert.ok(Number.isFinite(M)&&M>=h);if(f.want!==undefined)assert.equal(M,f.want);
   let om=Math.floor(M/H),rem=M%H,upper=Array(H-rem).fill(om).concat(Array(rem).fill(om+1)),lower=Array(h).fill(a),expected,ordTie=h;
   if(M<a*H){counts.below++;for(let i=H-h;i<H;i++)upper[i]--;lower=lower.map(x=>x+1);expected=lower.concat(upper)}
   else if(M>a*H){counts.above++;for(let i=0;i<h;i++)upper[i]++;lower=lower.map(x=>x-1);expected=lower.concat(upper)}
   else {counts.equal++;assert.ok(v.every(x=>x%pa===0n));let diff=Array.from({length:h},(_,i)=>l[i]/pa-v[i]/pa);ordTie=ord(diff,p);let R0=h-ordTie;if(f.s!==undefined)assert.equal(ordTie,f.s);
    expected=Array(R0).fill(a-1).concat(Array(N-2*R0).fill(a),Array(R0).fill(a+1));counts.equalResidueRanks++;if(R0===0)counts.homogeneous++}
   if(f.weighted){assert.ok(full.every((x,i)=>H*vp(x,p)+i>=a*H));let B0=mod(full[H]/p**BigInt(a-1),p),A0=mod(full[0]/pa,p);
    if(f.weighted==='regular'){assert.ok(A0!==B0);assert.equal(M,a*H);let B=full.slice(H).map(x=>x/p**BigInt(a-1));assert.equal(ord(B,p),ordTie);counts.weightedRegular++}
    else{assert.equal(A0,B0);assert.ok(M>a*H);counts.weightedSingular++}counts.gradedShapeChecks++}
   let cols=[],x=full;for(let i=0;i<N;i++){cols.push(x);x=R.mul(x,R.T)}
   let actual=smith(Array.from({length:N},(_,i)=>cols.map(c=>c[i])),p,20);expected.sort((x,y)=>x-y);assert.equal(actual.join(','),expected.join(','));counts.smithVectors++;counts.profiles++;
   for(let k=1;k<=Math.max(...actual)+2;k++){let eps;if(k<a)eps=M>=k*H?Math.min(h,M-k*H):0;else if(k>a)eps=M<=k*H?Math.min(h,k*H-M):0;else eps=M===a*H?ordTie:0;
    let b=h*Math.min(a,k)+Math.min(M,k*H)-h+eps;assert.equal(actual.reduce((x,y)=>x+Math.min(y,k),0),b);counts.cumulativeQuotients++}
  }
 }counts.ringPanels++;
}
console.log(JSON.stringify(counts));
