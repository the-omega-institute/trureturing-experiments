// Exact finite integer-enclosure replay for the parity rate-spread lower bound.
// Prior interval formula: Research #480; original palette threshold and sharp
// supercritical constant: Research #485 by Codex Research session 01a2705a.
// This is a finite audit of the new quantitative lower bound, not a proof of
// the asymptotic claim or a solution of the exact critical limit in #4372.
// Run: node experiments/parity-rate-critical-window/replay.js
// Expected output: {"panels":12430,"rows":66114,"cauchy":12430,"nonzero":3}
// Independent exact integer-enclosure audit (not a proof of the asymptotic result).
const D=10n**12n; const assert=(t,m)=>{if(!t)throw Error(m)};
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(x){if(x<=1n)return x;let u=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let v=(u+x/u)/2n;if(v>=u)return u;u=v}}
function rootBounds(n,d=1n){let z=D*D*n, lo=isqrt(z/d);return [lo,lo+(lo*lo*d===z?0n:1n)]}
function words(k,n,cb,p=[]){if(!n)return cb(p);for(let i=0;i<k;i++)words(k,n-1,cb,[...p,i])}
const sqrtI=new Map();function intRoot(n){if(!sqrtI.has(n))sqrtI.set(n,rootBounds(BigInt(n)));return sqrtI.get(n)}
let panels=0,rows=0,cauchy=0,nonzero=0,segmentChecks=0;
function audit(word,levels,allowedRatio){
 const K=levels.length,N=word.length, amin=levels[0],amax=levels[K-1];
 // Consecutive ratio minimum as exact fraction.
 let rn=levels[1],rd=levels[0];for(let j=1;j<K;j++)if(levels[j]*rd<rn*levels[j-1]){rn=levels[j];rd=levels[j-1]}
 let sumLo=0n,sumHi=0n,nonRecLo=0n,sqrtWLo=0n,sqrtWHi=0n;
 let cache=new Map();
 for(let i=0;i<N;i++){
  let V=0n,SL=0n,SH=0n,t=Array(K).fill(0),h=-1;
  for(let j=i;j<N;j++){
   let r=word[j],a=levels[r];V+=a*a;
   let key=r+":"+V, bounds=cache.get(key);if(!bounds){bounds=rootBounds(a*a,V);cache.set(key,bounds)}
   SL+=bounds[0];SH+=bounds[1];if(r>=h){h=r;t[r]++}
  }
  let w=N-i-t.reduce((a,b)=>a+b,0),Qhi=t.reduce((a,b)=>a+intRoot(b)[1],0n);
  // Check (2) via interval comparisons directed conservatively. R=amax/amin.
  let penHi=ceil(BigInt(w)*amin*D*D,amax*SL);
  assert(rn*(SL+2n*BigInt(K)*D)>=(rn-rd)*(2n*Qhi+penHi),"row bound");
  // Verify single-level root bound using lower S enclosure up to rounding:
  // comparison is strict except special all-unit row (then root exact).
  for(let r=0;r<K;r++)assert(SL>=intRoot(t[r])[1],"single class");
  // sqrt(length) <= sqrt(w)+sqrt(K) S_i, conservatively.
  assert(intRoot(N-i)[1]<=intRoot(w)[0]+intRoot(K)[0]*SL/D,"sqrt suffix");
  sumLo+=SL;sumHi+=SH;nonRecLo+=BigInt(w)*amin*D*D/(amax*SH);sqrtWLo+=intRoot(w)[0];sqrtWHi+=intRoot(w)[1];
  rows++;
 }
 // Finite Cauchy penalty (both all-sqrt-w version and universal integral lower).
 const hi=(x)=>ceil(x*x*amin,amax*sumLo);
 // Interval bounds can meet at exact equality (e.g. all terms zero); allow only
 // exact zero or verify a strict conservative comparison.
 assert(nonRecLo>=hi(sqrtWHi),"Cauchy with sqrt w");
 let U=ceil(2n*BigInt(N)*intRoot(N)[1],3n)-intRoot(K)[0]*sumLo/D;
 if(U<0n)U=0n;
 assert(nonRecLo>=hi(U),"Cauchy with suffix integral");
 if(U>0n)nonzero++;
 cauchy++;panels++;
}
for(let K=2;K<=4;K++)for(let R of [2,3,7,25])for(let n=1;n<=Math.min(6,9-K);n++)words(K,n,w=>audit(w,Array.from({length:K},(_,j)=>BigInt(R)**BigInt(j))));
for(let levels of [[1n,3n,8n],[2n,5n,13n],[1n,4n,7n,23n]])for(let n=1;n<=5;n++)words(levels.length,n,w=>audit(w,levels));
// Low-record, long suffix examples to verify nontrivial positive finite penalties.
for(let m of [12,16,20,24])for(let R of [50,100,500]){
 let w=[];for(let j=0;j<m;j++)w.push(1,...Array(m).fill(0));audit(w,[1n,BigInt(R)])
}
console.log(JSON.stringify({panels,rows,cauchy,nonzero}));
