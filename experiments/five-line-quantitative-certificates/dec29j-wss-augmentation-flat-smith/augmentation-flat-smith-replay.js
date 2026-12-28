'use strict';
const assert=require('node:assert/strict');
const C={ringPanels:0,powerDivisibilities:0,weightedLeadingTerms:0,basisCrossChecks:0,sharpNilpotenceBoundaries:0,binomialProfiles:0,fullSmithVectors:0,flatEquivalences:0,nearFlatSlopeBounds:0,slopeFlatBounds:0,flatBeyondSimpleSlope:0,mixedProfiles:0,mixedSlopeBounds:0,flatHorizonChecks:0};
function vp(x,p){if(!x)return Infinity;let v=0;while(x%p===0n){x/=p;v++}return v}
function bin(n,k){let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z}
const mod=(x,M)=>(x%M+M)%M;
function inv(a,M){let t=0n,n=1n,r=M,s=mod(a,M);while(s){let q=r/s;[t,n]=[n,t-q*n];[r,s]=[s,r-q*s]}assert.equal(r,1n);return mod(t,M)}
function smith(A,p,K){let M=p**BigInt(K),n=A.length;A=A.map(a=>a.map(x=>mod(x,M)));let ans=[];
 for(let i=0;i<n;i++){let v=Infinity,r=i,c=i;for(let j=i;j<n;j++)for(let k=i;k<n;k++){let z=vp(A[j][k],p);if(z<v){v=z;r=j;c=k}}assert.ok(v<K);ans.push(v);[A[i],A[r]]=[A[r],A[i]];for(let j=0;j<n;j++)[A[j][i],A[j][c]]=[A[j][c],A[j][i]];
  let q=p**BigInt(v),MM=M/q,iv=inv(A[i][i]/q,MM);
  for(let j=i+1;j<n;j++){assert.equal(A[j][i]%q,0n);let m=mod((A[j][i]/q)*iv,MM);for(let k=i+1;k<n;k++)A[j][k]=mod(A[j][k]-m*A[i][k],M);A[j][i]=0n}
 }return ans}
function content(A,p){return Math.min(...A.map(x=>vp(x,p)))}
function convPoly(a,b){let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c}
function binomial(l,a,p){return Array.from({length:l+1},(_,i)=>i===l?1n:i===0?2n*p**BigInt(a):0n)}
function ring(pn,r,max){let p=BigInt(pn),N=pn**r,h=N/pn,H=N-h,omega=Array.from({length:N+1},(_,i)=>i===0?0n:bin(N,i)),one=Array(N).fill(0n);one[0]=1n;
 const Tpow=[one],Ypow=[one];
 for(let m=1;m<=max;m++){let a=Tpow[m-1],b=Array(N).fill(0n),lead=a[N-1];for(let j=1;j<N;j++)b[j]=a[j-1]-lead*omega[j];Tpow.push(b);
  let y=Ypow[m-1],z=y.map((v,j)=>y[(j+N-1)%N]-v);Ypow.push(z)}
 const g=m=>Math.max(0,Math.floor((m-h)/H));
 function evaluate(P){assert.ok(P.length<=Ypow.length);return Array.from({length:N},(_,j)=>P.reduce((s,c,i)=>s+c*Ypow[i][j],0n))}
 return {p,N,h,H,Tpow,Ypow,g,evaluate,omega}}
for(let [pn,r] of [[3,1],[3,2],[3,3],[7,1],[7,2],[11,1]]){
 let p=BigInt(pn),N=pn**r,h=N/pn,H=N-h,max=h+5*H+3,R=ring(pn,r,max),u=mod(-R.omega[h]/p,p);assert.ok(u!==0n);
 for(let m=0;m<=max;m++){let d=R.g(m),j=m<H+h?m:m-d*H;assert.equal(content(R.Tpow[m],p),d);assert.equal(content(R.Ypow[m],p),d);C.powerDivisibilities++;
  const wt=R.Tpow[m].map((x,i)=>H*vp(x,p)+i);assert.equal(Math.min(...wt),m);assert.equal(wt.filter(x=>x===m).length,1);assert.equal(wt[j],m);
  let U=1n;for(let k=0;k<d;k++)U=U*u%p;assert.equal(mod(R.Tpow[m][j]/p**BigInt(d),p),U);C.weightedLeadingTerms++;
  let yy=Array(N).fill(0n);for(let i=0;i<N;i++)for(let j=0;j<=i;j++)yy[j]+=R.Tpow[m][i]*BigInt((-1)**(i-j))*bin(i,j);
  assert.equal(yy.join(','),R.Ypow[m].join(','));C.basisCrossChecks++;
 }
 for(let a=1;a<=4;a++){assert.equal(content(R.Tpow[h+a*H],p),a);assert.equal(content(R.Tpow[h+a*H-1],p),a-1);C.sharpNilpotenceBoundaries++}
 for(let a=1;a<=4;a++)for(let delta of [-2,-1,0,1,2]){let l=h+a*H+delta;if(l<1||l>max)continue;let B=binomial(l,a,p),v=R.evaluate(B),s=content(v,p),flat=s===a;assert.equal(flat,l>=h+a*H);C.flatEquivalences++;C.binomialProfiles++;
  if(N*a<=l){assert.ok(flat);C.slopeFlatBounds++}if(H*a<=l){assert.ok(s>=a-1);C.nearFlatSlopeBounds++}if(flat&&N*a>l)C.flatBeyondSimpleSlope++;
  if(N<=27){let mat=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>v[(i-j+N)%N])),ss=smith(mat,p,20);assert.equal(ss[0],s);assert.equal(ss.every(x=>x===a),flat);C.fullSmithVectors++}
 }
 C.ringPanels++;
}
for(let pn of [3,7,11]){
 const p=BigInt(pn);for(let l1=2;l1<=6;l1++)for(let a1=1;a1<=3;a1++)for(let l2=2;l2<=5;l2++)for(let a2=1;a2<=2;a2++){
  const P=convPoly(binomial(l1,a1,p),binomial(l2,a2,p)),a=a1+a2,lam=l1+l2;let last=a,flats=true;
  for(let r=1;r<=2;r++){let N=pn**r,H=N-N/pn,R=ring(pn,r,lam),s=content(R.evaluate(P),p);assert.ok(s<=last);last=s;if(!flats)assert.ok(s<a);if(s<a)flats=false;C.flatHorizonChecks++;
   let maxSlope=[a1,l1];if(a2*l1>a1*l2)maxSlope=[a2,l2];if(N*maxSlope[0]<=maxSlope[1]){assert.equal(s,a);C.mixedSlopeBounds++}if(H*maxSlope[0]<=maxSlope[1])assert.ok(s>=a-1);
  }C.mixedProfiles++;
 }
}
console.log(JSON.stringify(C));
