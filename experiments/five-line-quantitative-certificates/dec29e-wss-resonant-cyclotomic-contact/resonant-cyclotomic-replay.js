'use strict';
const assert=require('node:assert/strict');
const counts={rootPairs:0,cyclotomicCandidates:0,exactHistograms:0,generatedClasses:0,rejectedTieContacts:0,traceCongruences:0,normCongruences:0,sharpNoncyclotomic:0,lowerRootPowerContacts:0};
function choose(n,k){let a=1n; for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a}
function vp(x,p){if(x===0n)return Infinity;let r=0;while(x%BigInt(p)===0n){x/=BigInt(p);r++}return r}
for(const [p,s] of [[3,0],[3,1],[3,2],[3,3],[7,0],[7,1],[11,0]]){
 const h=p**s, d=(p-1)*h,N=p*h, mod=BigInt(p)**24n;
 const q=Array.from({length:d+1},(_,i)=>Array.from({length:p},(_,j)=>j*h<i?0n:choose(j*h,i)).reduce((a,b)=>a+b,0n));
 assert.equal(q[d],1n);assert.equal(q[0],BigInt(p));
 const red=x=>(x%mod+mod)%mod;
 function mul(a,b){let c=Array(2*d-1).fill(0n);for(let i=0;i<d;i++)if(a[i])for(let j=0;j<d;j++)if(b[j])c[i+j]+=a[i]*b[j];for(let i=2*d-2;i>=d;i--){let z=red(c[i]);if(z)for(let j=0;j<d;j++)c[i-d+j]-=z*q[j]}return c.slice(0,d).map(red)}
 function vec(a){return Array.from({length:d},(_,i)=>BigInt(a[i]||0))}
 const one=vec([1]),alpha=vec([0,1]),zeta=vec([1,1]);
 function add(a,b){return a.map((x,i)=>red(x+b[i]))}
 function sub(a,b){return a.map((x,i)=>red(x-b[i]))}
 function pow(a,n){let z=one;while(n){if(n%2)z=mul(z,a);a=mul(a,a);n=Math.floor(n/2)}return z}
 function grade(a){return Math.min(...a.map((x,i)=>d*vp(x,p)+i))}
 function Fscale(t){let r=t; for(let j=0;j<=s;j++)r+=(j===0?(p-2)*h:(p-1)*p**(s-j))*Math.min(t,h*p**j);return r}
 function ram(j){return j%N===0?d:j%h===0?-h:0}
 const moments=Array.from({length:d},(_,i)=>Array.from({length:i+1},(_,j)=>choose(i,j)*BigInt((-1)**(i-j)*ram(j))).reduce((a,b)=>a+b,0n));
 function trace(a){return a.reduce((x,v,i)=>x+v*moments[i],0n)}
 function det(a){let n=a.length,sgn=1n,prev=1n;for(let i=0;i<n-1;i++){let r=i;while(r<n&&!a[r][i])r++;if(r===n)return 0n;if(r!==i){[a[i],a[r]]=[a[r],a[i]];sgn=-sgn;}let x=a[i][i];for(let j=i+1;j<n;j++){for(let k=i+1;k<n;k++)a[j][k]=(a[j][k]*x-a[j][i]*a[i][k])/prev;a[j][i]=0n}prev=x}return sgn*a[n-1][n-1]}
 function norm(a){const cols=[];let b=a;for(let i=0;i<d;i++){cols.push(b);b=mul(b,alpha)}return det(Array.from({length:d},(_,i)=>cols.map(c=>c[i])))}
 const roots=[];for(let j=1;j<N;j++)if(j%p!==0)roots.push([j,sub(pow(zeta,j),one)]);
 for(let [i,a] of roots)for(let [j,b] of roots)if(i!==j){assert.equal(grade(sub(a,b)),p**vp(BigInt(i-j),p));counts.rootPairs++}
 const shifts=new Set(); for(let t=2;t<=h+5;t++)if(!Array.from({length:s+1},(_,j)=>p**j).includes(t)){shifts.add(t);const beta=add(alpha,pow(alpha,t)),gamma=add(one,beta);
  assert.equal(grade(beta),1);const nearest=Math.max(...roots.map(([,a])=>grade(sub(beta,a))));assert.equal(nearest,t);counts.generatedClasses++;
  let Qval=one;for(let [,a]of roots)Qval=mul(Qval,sub(beta,a));
  const m=grade(Qval);assert.equal(m*h,Fscale(t*h));counts.exactHistograms++;
  for(let r=1;r<=s+1;r++){let power=p**(s+1-r);assert.equal(grade(sub(pow(gamma,power),pow(zeta,power)))>h,t>p**(r-1));counts.lowerRootPowerContacts++}
  if(t>h){for(let j of [1,2,p,p*p,N]){assert.ok(vp(trace(pow(gamma,j))-BigInt(ram(j)),p)>=Math.floor(m/d)+vp(BigInt(j),p));counts.traceCongruences++}
   if(d<=18){assert.ok(vp(norm(gamma)-1n,p)>=Math.floor(m/d));counts.normCongruences++}
  }
 }
 // Uniformizer sample family: no finite nearest distance reaches a power threshold.
 for(let c=1;c<p;c++)for(let k=1;k<=h+2;k++){
  const beta=add(alpha,pow(alpha,k).map(x=>red(BigInt(c)*x)));
  if(grade(beta)!==1)continue;
  const t=Math.max(...roots.map(([,a])=>grade(sub(beta,a))));if(!Number.isFinite(t))continue;
  assert.ok(!Array.from({length:s+1},(_,j)=>p**j).includes(t));counts.rejectedTieContacts++;
 }
 // All integer m at or above the baseline have an abstract perturbation;
 // classify the cyclotomic-compatible ones by the exact inverse contact.
 for(let m=d;m<=(s+3)*d;m++){
  const i=m%d,k=Math.floor(m/d),P=q.slice();P[i]-=(i===0&&k===1?2n:1n)*BigInt(p)**BigInt(k);
  assert.equal(vp(P[0],p),1);assert.ok(P.slice(1,d).every(x=>x%BigInt(p)===0n));assert.equal(d*vp(q[i]-P[i],p)+i,m);
  let t;if(m>(s+1)*d)t=h*(m-((s+1)*d-h));else{const j=Math.min(s,Math.floor((m-d)/d));t=h*p**j+(m-(j+1)*d)*p**j}
  assert.equal(Fscale(t),m*h);const compatible=t%h===0&&!Array.from({length:s+1},(_,j)=>h*p**j).includes(t);
  if(m>(s+1)*d)assert.ok(compatible);
  if(m===(s+1)*d){assert.ok(!compatible);counts.sharpNoncyclotomic++}
  counts.cyclotomicCandidates++;
 }
}
console.log(JSON.stringify(counts));
