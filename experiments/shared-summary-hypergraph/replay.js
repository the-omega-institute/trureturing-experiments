let seed=87654321;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
function* lists(n,k){if(!n){yield [];return}for(const a of lists(n-1,k))for(let i=0;i<k;i++)yield [...a,i]}
function literal(w,F,B,h,k){let X=w.flatMap((m,i)=>Array(m).fill(i)),S=Array.from({length:k},()=>Array(w.length).fill(0)),N=0;
for(let i=0;i<X.length;i++)for(let j=0;j<X.length;j++)if(i!==j&&(F>>X[i]&1)&&(B>>X[j]&1)){N++;S[h[X[i]]][X[j]]++}
return [S.reduce((s,r)=>s+Math.max(0,...r),0),N]}
let literalPanels=0,emptyLegal=0;
function mono(e,h){return e.length>0&&e.every(i=>h[i]===h[e[0]])}
function panel(w,F,B,h,k){let m=Math.max(0,...w.map((z,i)=>B>>i&1?z:0)),E=m?w.flatMap((z,i)=>z===m&&(B>>i&1)?[i]:[]):[];
let [a,N]=literal(w,F,B,h,k),[b]=literal(w,F,B,w.map((_,i)=>i),w.length);
if(b-a!==(E.length>=2&&E.every(i=>F>>i&1)&&mono(E,h)?m:0))throw Error("literal");
literalPanels++;emptyLegal+=!N}
for(let n=1;n<=3;n++)for(let w of lists(n,3))for(let F=0;F<1<<n;F++)for(let B=0;B<1<<n;B++)for(let k=1;k<=3;k++)for(let h of lists(n,k))panel(w,F,B,h,k);
for(let t=0;t<4000;t++){let n=4+rnd(3),w=Array.from({length:n},()=>rnd(5));panel(w,rnd(1<<n),rnd(1<<n),w.map(()=>rnd(5)),5)}
const fact=n=>{let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return x};
const fall=(n,s)=>s>n?0n:fact(n)/fact(n-s);
const choose=(n,s)=>s>n?0n:fall(n,s)/fact(s);
const cap=(n,k)=>Array.from({length:k},(_,i)=>Math.floor(n/k)+(i<n%k));
const edges=n=>Array.from({length:1<<n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>i>>j&1)).filter(e=>e.length>=2);
const loss=(H,h)=>H.reduce((a,[e,w])=>a+(mono(e,h)?w:0n),0n);
function expScaled(H,h,r){let R=r.reduce((a,b)=>a+b,0),x=0n;for(let [e,w] of H){let used=new Set(e.map(i=>h[i]).filter(x=>x>=0));if(used.size>1)continue;let u=e.filter(i=>h[i]<0).length;
x+=w*(used.size?fall(r[[...used][0]],u):r.reduce((a,b)=>a+fall(b,u),0n))*fact(R-u)}return x}
function* completions(h,r){let i=h.indexOf(-1);if(i<0){yield h.slice();return}
for(let j=0;j<r.length;j++)if(r[j]){h[i]=j;r[j]--;yield*completions(h,r);r[j]++;h[i]=-1}}
function* sizes(n,k){if(k===1){yield [n];return}for(let i=0;i<=n;i++)for(let v of sizes(n-i,k-1))yield [i,...v]}
let conditional=0,greedy=0,balanced=0,minimax=0,realization=0;
for(let n=1;n<=7;n++)for(let k=1;k<=n+2;k++){let b=cap(n,k),all=edges(n);
for(let s=2;s<=n;s++){let E=all.filter(e=>e.length===s),v=b.reduce((a,z)=>a+choose(z,s),0n),min=null;
for(let p of sizes(n,k)){let q=p.reduce((a,z)=>a+choose(z,s),0n);if(min===null||q<min)min=q}
if(min!==v)throw Error("uniform minimum");balanced++;
let hist=E.map(()=>0n),count=0n;
for(let h of completions(Array(n).fill(-1),b.slice())){count++;E.forEach((e,i)=>{if(mono(e,h))hist[i]++})}
if(hist.some(x=>x*choose(n,s)!==count*v))throw Error("exposure");minimax++}
for(let t=0;t<3;t++){let H=all.filter(()=>rnd(4)===0).map(e=>[e,BigInt(rnd(9)+1)]),h=Array(n).fill(-1),r=b.slice(),initial=expScaled(H,h,r);
for(let i=0;i<n;i++){let R=n-i,x=expScaled(H,h,r),sum=0n,C=0n;for(let q of completions(h.slice(),r.slice())){sum+=loss(H,q);C++}
if(sum*fact(R)!==x*C)throw Error("conditional");conditional++;
let best=null,jstar=-1,a=0n;
for(let j=0;j<k;j++)if(r[j]){let v=r[j];h[i]=j;r[j]--;let y=expScaled(H,h,r);a+=BigInt(v)*y;
if(best===null||y<best){best=y;jstar=j}h[i]=-1;r[j]++}
if(a!==x)throw Error("tower");h[i]=jstar;r[jstar]--}
if(loss(H,h)*fact(n)>initial)throw Error("bound");greedy++;
let w=Array(n).fill(2),F=(1<<n)-1;
for(let [e,z] of H){let B=e.reduce((a,i)=>a|(1<<i),0);if(literal(w,F,B,w.map((_,i)=>i),n)[0]-literal(w,F,B,h,k)[0]!==2*Number(mono(e,h)))throw Error("realization");realization++}
}}
const result={literalPanels,emptyLegal,conditional,greedy,balanced,minimax,realization};
console.log(JSON.stringify(result));
