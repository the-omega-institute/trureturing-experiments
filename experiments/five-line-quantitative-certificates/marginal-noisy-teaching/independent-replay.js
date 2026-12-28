"use strict";
const B=BigInt, range=n=>Array.from({length:n},(_,i)=>i);
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
let panels=0,strategies=0,pairChecks=0;
for(let M=2;M<=24;M++)for(let P=0;P<=Math.floor(M/2);P++)for(let A=0;A<=Math.floor(M/2);A++){
 const m=B(M),p=B(P),a=B(A), unique=new Map();
 const val=(d,S,t)=>{const q=[m-2n*p+t,p-t,p-t,t];let r=a*m;for(let y=0;y<4;y++)if(S>>y&1)r+=(m-a)*q[y]-a*q[y^d];return r;};
 for(let d=0;d<4;d++)for(let S=0;S<16;S++){const x=val(d,S,0n),y=val(d,S,p);unique.set(x+","+y,[x,y]);strategies++;}
 const vs=[...unique.values()];let best=[a*m,1n];
 function upd(x,y){if(x*best[1]<best[0]*y)best=[x,y];}
 for(const [x,y] of vs){upd(max(x,y),1n);for(const [u,v] of vs){const dx=x-y,du=u-v;if(dx<0n&&du>0n){const den=du-dx;upd(x*du-u*dx,den);pairChecks++;}}}
 const expected=min(2n*a*m,p*(2n*a+m));
 if(2n*best[0]!==expected*best[1])throw Error("n=2 minimax");
 // Universal-private strategy with minority at 0 and decoder singleton 0; majority chooses d=1 or 3.
 if(2n*a<m&&expected<2n*a*m){for(let t=0n;t<=p;t++){
   const s1=val(1,2,t),s3=val(3,8,t);
   if((m-2n*a)*s1+m*s3!==expected*(m-a))throw Error("private risk");
 }}
 panels++;
}
const pop=x=>{let n=0;while(x){n+=x&1;x>>=1;}return n;};
let seed=198530;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/2**32*n);};
let wide=0, laws=0, weights=0,bayes=0,hetero=0,overlaps=0;
for(let n=2;n<=7;n++){
 const N=1<<n,E=B(N/2),m=10000n;
 for(let trial=0;trial<300;trial++){
  const a=B(1+rnd(Math.floor(Number(m/(2n+B(n-2)*E))))),K=2n*a*E+m-2n*a,den=B(n)*E*(m-a);
  const q=range(N).map(d=>d===0?0n:B(pop(d))*K-a*B(n)*E);
  if(q.some(x=>x<0n)||q.reduce((s,v)=>s+v,0n)!==den)throw Error("code law");weights+=N;wide++;
  // Construct arbitrary correlated noise via mixtures of cyclic orbit uniform masks. All bits have same marginal.
  const L=range(N).map(()=>0n);
  for(let z=0;z<1+rnd(12);z++){
    let d=rnd(N),w=B(1+rnd(5));for(let i=0;i<n;i++){L[d]+=w;d=((d<<1)&(N-1))|(d>>(n-1));}
  }
  let W=L.reduce((s,v)=>s+v,0n),P=L.reduce((s,v,d)=>s+(d&1?v:0n),0n);
  if(2n*P>W){L[0]+=2n*P-W;W=2n*P;}
  for(let i=0;i<n;i++)if(L.reduce((s,v,d)=>s+(d>>i&1?v:0n),0n)!==P)throw Error("marginal");
  let risk=a*(W-L[0])*den+(m-a)*L.reduce((s,v,d)=>s+v*q[d],0n);
  if(risk*E!==P*K*den)throw Error("wide risk");laws++;
  // Isotropic law and full exact pairwise Bayes upper.
  const iso=range(N).map(d=>d===0?E*W-B(N-1)*P:P);
  const expected=min(a*E*W,P*K);
  for(let d=1;d<N;d++){let r=0n;for(let y=0;y<N;y++)r+=min((m-a)*iso[y],a*iso[y^d]);if(r!==expected)throw Error("isotropic Bayes");bayes++;}
 }
}
for(let n=1;n<=5;n++)for(let trial=0;trial<100;trial++){
 const m=20n,N=1<<n,ps=range(n).map(()=>B(rnd(11))),p=ps.reduce((a,b)=>min(a,b)),D=m-2n*p;
 // common denominator m*N*D^n when D>0. Exact universal erasure+independent allocation.
 const den=D===0n?B(N):m*B(N)*D**B(n);
 const law=range(N).map(d=>{
  if(D===0n)return 1n;
  let prod=1n;for(let i=0;i<n;i++)prod*=d>>i&1?ps[i]-p:D-(ps[i]-p);
  return 2n*p*D**B(n)+B(N)*D*prod;
 });
 if(law.reduce((s,v)=>s+v,0n)!==den)throw Error("hetero norm");
 for(let i=0;i<n;i++)if(m*law.reduce((s,v,d)=>s+(d>>i&1?v:0n),0n)!==ps[i]*den)throw Error("hetero marginal");
 for(let d=1;d<N;d++){let overlap=law.reduce((s,v,y)=>s+min(v,law[y^d]),0n);if(m*overlap<2n*p*den)throw Error("fidelity bound");overlaps++;}
 hetero++;
}
console.log({panels,strategies,pairChecks,wide,laws,weights,bayes,hetero,overlaps});
const choose=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*B(n-j+1)/B(j);return x;};
let lpPanels=0,lpTerms=0,lpPairs=0;
for(let n=1;n<=9;n++)for(let trial=0;trial<120;trial++){
 const N=1<<n, M=100n,A=B(rnd(51)),q=range(n+1).map(()=>B(rnd(13))),W=q.reduce((s,v,l)=>s+v*choose(n,l),0n);
 if(W===0n)continue;
 const P=q.reduce((s,v,l)=>s+v*choose(n-1,l-1),0n);
 if(2n*P>W)continue;
 lpPanels++;
 for(let k=1;k<=n;k++){
  const d=(1<<k)-1;
  let literal=0n,grouped=0n;
  for(let y=0;y<N;y++)literal+=min((M-A)*q[pop(y)],A*q[pop(y^d)]);
  for(let j=0;j<=k;j++)for(let l=0;l<=n-k;l++){grouped+=choose(k,j)*choose(n-k,l)*min((M-A)*q[j+l],A*q[k-j+l]);lpTerms++;}
  if(literal!==grouped||literal>A*W)throw Error("LP group");lpPairs++;
 }
}
console.log({lpPanels,lpTerms,lpPairs});
