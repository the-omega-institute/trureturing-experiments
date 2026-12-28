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

const counts={profiles:0,smithVectors:0,cumulativeQuotients:0,below:0,above:0,tieEqual:0,tieUnequal:0,finiteTieChecks:0,depthBudgetChecks:0};
const mod=(x,M)=>(x%M+M)%M;
function inv(a,M){let t=0n,n=1n,r=M,s=mod(a,M);while(s){let q=r/s;[t,n]=[n,t-q*n];[r,s]=[s,r-q*s]}assert.equal(r,1n);return mod(t,M)}
function smith(A,p,K){let M=p**BigInt(K),n=A.length;A=A.map(a=>a.map(x=>mod(x,M)));let ans=[];
 for(let i=0;i<n;i++){let v=Infinity,r=i,c=i;for(let j=i;j<n;j++)for(let k=i;k<n;k++){let z=vp(A[j][k],p);if(z<v){v=z;r=j;c=k}}assert.ok(v<K);ans.push(v);[A[i],A[r]]=[A[r],A[i]];for(let j=0;j<n;j++)[A[j][i],A[j][c]]=[A[j][c],A[j][i]];
  let q=p**BigInt(v),MM=M/q,iv=inv(A[i][i]/q,MM);
  for(let j=i+1;j<n;j++){assert.equal(A[j][i]%q,0n);let m=mod((A[j][i]/q)*iv,MM);for(let k=i+1;k<n;k++)A[j][k]=mod(A[j][k]-m*A[i][k],M);A[j][i]=0n}
 }return ans}
for(let pn of [3,7,11]){
 const p=BigInt(pn),Fs=[];for(let d=2;d<=9;d++){if(Array.from({length:6},(_,s)=>(pn-1)*pn**s).includes(d))continue;let P=Array(d+1).fill(0n);P[0]=p;P[d]=1n;Fs.push({P})}
 for(let s=0;s<=(pn===3?2:0);s++){let h=pn**s,d=(pn-1)*h,i=d-h;
  for(let [r,j,c] of [[1,0,2],[1,1,1],[s+1,i,1],[s+1,i,-1],[s+2,i,1]]){let P=Q(pn,s+1);P[j]-=BigInt(c)*p**BigInt(r);Fs.push({P,res:s})}
 }
 for(let {P,res}of Fs)for(let D of [3,4]){let d=P.length-1,b=p+p**BigInt(D-1),Bpoly=Array(d+2).fill(0n);for(let i=0;i<=d;i++){Bpoly[i]-=b*P[i];Bpoly[i+1]+=P[i]}
  assert.equal(vp(Bpoly[0],p),2);assert.equal(vp(Bpoly.reduce((s,c,i)=>s+c*p**BigInt(i),0n),p),D);counts.depthBudgetChecks++;
  let R=makeRing(Bpoly),L=makeRing(P),G=R.add(R.one,R.T),g=L.add(L.one,L.T);
  for(let n=1;n<=5;n++){let order=pn**(n-1),w=R.sub(R.pow(G,order),R.one),v=L.sub(L.pow(g,order),L.one),H=(1n+b)**BigInt(order)-1n;
   const B=Math.min(...v.map((x,i)=>d*vp(x,p)+i));assert.equal(vp(H,p),n);
   let cols=[],x=w;for(let i=0;i<R.d;i++){cols.push(x);x=R.mul(x,R.T)}
   let actual=smith(Array.from({length:R.d},(_,i)=>cols.map(c=>c[i])),p,30);
   let a=Math.floor(B/d),r=B%d,low=Array(d-r).fill(a).concat(Array(r).fill(a+1)),expected;
   let equalResidue=false;
   if(B<d*n){counts.below++;low[d-1]--;expected=low.concat(n+1)}
   else if(B>d*n){counts.above++;low[0]++;expected=low.concat(n-1)}
   else {let hi=mod(H/p**BigInt(n),p),lo=mod(v[0]/p**BigInt(n),p);equalResidue=hi===lo;assert.equal(hi,1n);
    if(equalResidue){counts.tieEqual++;expected=Array(d+1).fill(n)}else{counts.tieUnequal++;expected=Array(d-1).fill(n).concat([n-1,n+1])}
    assert.ok(res!==undefined);let h=pn**res,i=d-h,c=(Q(pn,res+1)[i]-P[i])/p**BigInt(res+1);assert.equal(equalResidue,mod(c,p)===p-1n);counts.finiteTieChecks++;
   }
   expected.sort((a,b)=>a-b);assert.equal(actual.join(','),expected.join(','));counts.smithVectors++;
   for(let k=1;k<=Math.max(...actual)+2;k++){let e=(Math.sign(n-k)===Math.sign(B-d*k)&&(n!==k||equalResidue))?1:0;
    let q=Math.min(n,k)+Math.min(B,d*k)-1+e;
    assert.equal(actual.reduce((s,x)=>s+Math.min(x,k),0),q);counts.cumulativeQuotients++}
  }counts.profiles++;
 }
}
console.log(JSON.stringify(counts));
