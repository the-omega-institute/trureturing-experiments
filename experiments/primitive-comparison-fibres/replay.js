// Exact primitive fixed-content comparison-fibre replay.
// Arbitrary equality/inequality graph signatures, period divisor inversion,
// independent literal word comparison, and complete partition count formula.
// Run: node experiments/primitive-comparison-fibres/replay.js
// Expected: {"panels":588,"wordChecks":8828,"sigs":21274,"partitionChecks":1217,"nonprimitive":66,"zeroFibres":15416}
// This is finite mathematical replay; not the iid meet law or Lean verification.
// Primitive fixed-content equality-graph signature law. All counts BigInt.
const assert=(b,m)=>{if(!b)throw Error(m)}
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function mu(n){let sign=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;if(n%p===0)return 0;sign=-sign;while(n%p===0)n/=p}return n>1?-sign:sign}
function parts(n,k,cb,a=[]){if(k===1){if(n>0)cb([...a,n]);return}for(let j=1;j<=n-k+1;j++)parts(n-j,k-1,cb,[...a,j])}
function allWords(F,cb,a=[]){if(F.every(x=>x===0)){cb(a);return}for(let j=0;j<F.length;j++)if(F[j]){F[j]--;allWords(F,cb,[...a,j]);F[j]++}}
function primitive(w){for(let s=1;s<w.length;s++)if(w.every((v,i)=>v===w[(i+s)%w.length]))return false;return true}
function components(d,E){let p=Array.from({length:d},(_,i)=>i);let root=x=>{while(p[x]!==x)x=p[x];return x};for(let [i,j]of E)p[root(i%d)]=root(j%d);let a=new Map();for(let i=0;i<d;i++){let r=root(i);a.set(r,(a.get(r)||0)+1)}return [...a.values()]}
function coef(sizes,F){let dp=new Map([[Array(F.length).fill(0).join(','),1n]]);for(let w of sizes){let next=new Map();for(let [k,c] of dp){let v=k.split(',').map(Number);for(let i=0;i<F.length;i++)if(v[i]+w<=F[i]){let u=v.slice();u[i]+=w;let z=u.join(',');next.set(z,(next.get(z)||0n)+c)}}dp=next}return dp.get(F.join(','))||0n}
function ecount(F,E){let q=F.reduce((a,b)=>a+b),h=F.reduce(gcd),ans=0n;for(let r=1;r<=h;r++)if(h%r===0&&mu(r)){ans+=BigInt(mu(r))*coef(components(q/r,E),F.map(f=>f/r))}return ans}
function signature(F,E,mask){let same=E.filter((_,i)=>mask>>i&1),diff=E.filter((_,i)=>!(mask>>i&1)),ans=0n;for(let x=0;x<1<<diff.length;x++){let J=diff.filter((_,i)=>x>>i&1);ans+=BigInt(J.length%2?-1:1)*ecount(F,[...same,...J])}return ans}
function factorial(n){let x=1n;for(let j=2;j<=n;j++)x*=BigInt(j);return x}
function multi(F){if(F.some(x=>x<0))return 0n;return factorial(F.reduce((a,b)=>a+b))/F.reduce((a,x)=>a*factorial(x),1n)}
function partitionCount(F,blocks){let q=F.reduce((a,b)=>a+b),h=F.reduce(gcd),ans=0n;for(let r=1;r<=h;r++)if(h%r===0&&mu(r)){let d=q/r,B=blocks.map(v=>[...new Set(v.map(x=>x%d))]),seen=new Set(),ok=true;
 for(let b of B)for(let v of b){if(seen.has(v))ok=false;seen.add(v)}if(!ok)continue;
 let R=F.map(f=>f/r),tot=0n;function inj(i,used){if(i===B.length){tot+=multi(R);return}for(let j=0;j<R.length;j++)if(!used.has(j)&&R[j]>=B[i].length){R[j]-=B[i].length;used.add(j);inj(i+1,used);used.delete(j);R[j]+=B[i].length}}inj(0,new Set());ans+=BigInt(mu(r))*tot;
 }return ans}
function random(n){seed=(1664525*seed+1013904223)>>>0;return seed%n}
let seed=12345,panels=0,wordChecks=0,sigs=0,partitionChecks=0,nonprimitive=0,zeroFibres=0;
for(let q=2;q<=8;q++)for(let ell=2;ell<=Math.min(q,3);ell++)parts(q,ell,F=>{
 let graphs=[];
 for(let j=0;j<6;j++){let E=[];for(let k=0;k<5;k++)E.push([random(q),random(q)]);graphs.push(E)}
 // complete comparison graph on four scattered sampled indices, permitting collisions.
 let pos=Array.from({length:Math.min(4,q)},(_,i)=>(i*3+1)%q),E=[];for(let i=0;i<pos.length;i++)for(let j=i+1;j<pos.length;j++)E.push([pos[i],pos[j]]);graphs.push(E)
 let literal=graphs.map(E=>Array(1<<E.length).fill(0n));let denom=0n;
 allWords(F.slice(),w=>{wordChecks++;if(!primitive(w)){nonprimitive++;return}denom++;graphs.forEach((E,i)=>{let mask=0;E.forEach(([u,v],j)=>{if(w[u]===w[v])mask|=1<<j});literal[i][mask]++})})
 assert(denom===ecount(F,[]),'denom')
 graphs.forEach((E,i)=>{let total=0n;for(let m=0;m<1<<E.length;m++){let a=signature(F,E,m);assert(a===literal[i][m]&&a>=0n,'signature mismatch');total+=a;sigs++;if(a===0n)zeroFibres++}assert(total===denom,'normalization');panels++})
 // All partitions of the selected position list, via restricted-growth assignments.
 function partition(labels=[],used=0){if(labels.length<pos.length){for(let j=0;j<=used;j++){if(labels.length===0&&j>0)continue;partition([...labels,j],Math.max(used,j+1))}return}
  let B=Array.from({length:used},(_,j)=>pos.filter((_,i)=>labels[i]===j)),mask=0,k=0;
  for(let i=0;i<pos.length;i++)for(let j=i+1;j<pos.length;j++){if(labels[i]===labels[j])mask|=1<<k;k++}
  // Complete partition equality forces repeats to be one block; impossible otherwise.
  assert(partitionCount(F,B)===literal.at(-1)[mask],'partition injection');partitionChecks++;
 }
 partition()
});
console.log(JSON.stringify({panels,wordChecks,sigs,partitionChecks,nonprimitive,zeroFibres}));
