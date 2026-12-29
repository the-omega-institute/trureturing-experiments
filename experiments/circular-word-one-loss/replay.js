// Exact finite canonical replay for the one-loss fixed-content circular-word problem.
// Original equality classification and cut graph: Research #486, Codex Research
// session 01a2705a. The one-loss follow-up is explicitly outside Requests #4373.
// The independent check uses retained-edge union-find components, direct LCP
// from literal words, and a separate binary-mask rotation XOR run audit.
// Run: node experiments/circular-word-one-loss/replay.js
// Expected output: {"literal":142407,"primitive":142331,"excludedHist":35,"oneLossClasses":181,"mergeChecks":1920,"reject":9,"binaryWords":262125,"binaryContents":30,"gcd2":14}
// This finite check is not Lean verification or a classification of drops >=2.
// Independent exact cyclic-word audit. Quotient by rotations and label renaming only.
const assert=(b,m)=>{if(!b)throw Error(m)};
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function normalize(w){let M=new Map();return w.map(x=>{if(!M.has(x))M.set(x,M.size);return M.get(x)})}
function canon(w){let best=null;for(let i=0;i<w.length;i++){let v=normalize(w.slice(i).concat(w.slice(0,i))).join(',');if(best===null||v<best)best=v}return best}
function hist(w){let M=new Map();for(let x of w)M.set(x,(M.get(x)||0)+1);return [...M.values()].sort((a,b)=>a-b)}
function equality(f){let a=[...new Set(f)];return a.length===1?a[0]===1:a.length<=3&&gcd(a[0],a[1])===1&&(a.length===2||a[0]+a[1]===a[2])}
// Literal all-pair longest common prefix. -1 denotes nonprimitive.
function gap(w){let q=w.length,C=0;for(let i=0;i<q;i++)for(let s=1;s<=q/2;s++){
 let j=0;while(j<q&&w[(i+j)%q]===w[(i+j+s)%q])j++;
 if(j===q)return -1;C=Math.max(C,j)
}return C}
function partitions(n,cb,w=[0],k=1){if(w.length===n){if(k>1)cb(w);return}
 for(let x=0;x<=k;x++)partitions(n,cb,[...w,x],Math.max(k,x+1))
}
function contents(n,cb,f=[],m=1){if(n===0){if(f.length>=2)cb(f);return}
 for(let a=m;a<=n;a++)contents(n-a,cb,[...f,a],a)
}
function add(M,f,w){let key=f.join(',');if(!M.has(key))M.set(key,new Set());M.get(key).add(canon(w))}
function mergeAudit(q,L,cb){
 for(let s=1;s<=q/2;s++){
  let g=gcd(q,s);if(g>=L)continue;
  // Union-find on retained undirected edges instead of path following.
  let p=Array.from({length:q},(_,i)=>i);
  function find(x){while(p[x]!==x)x=p[x];return x}
  for(let i=L;i<q;i++)p[find(i)]=find((i+s)%q);
  let path=normalize(p.map((_,i)=>find(i))),K=Math.max(...path)+1;
  assert(K===L,'component count');assert(gap(path)===q-L,'refinement equality');
  let proper=Array(L).fill(false);
  for(let i=0;i<q;i++)if(path[(i-s+q)%q]!==path[i])proper[path[i]]=true;
  assert(proper.filter(Boolean).length>=2,'proper paths');
  assert((proper.filter(Boolean).length===2)===(g===L-1),'two proper iff');
  for(let a=0;a<L;a++)for(let b=a+1;b<L;b++){
   let w=path.map(x=>x===b?a:x),C=gap(w),rej=g===L-1&&proper[a]&&proper[b];
   assert((C<0)===rej,'primitive merge rejection');
   if(!rej)assert(C>=q-L,'lower agreement');
   cb(w,C,rej);
  }
 }
}
let literal=0,primitive=0,excludedHist=0,oneLossClasses=0,mergeChecks=0,reject=0;
for(let q=2;q<=10;q++){
 let lit=new Map(),constructed=new Map(),best=new Map();
 partitions(q,w=>{
  literal++;let f=hist(w),C=gap(w);if(C<0)return;primitive++;
  let key=f.join(',');best.set(key,Math.max(best.get(key)??-1,C));
  if(!equality(f)&&C===q-f.length-1)add(lit,f,w);
 });
 for(let L=3;L<=q;L++)mergeAudit(q,L,(w,C,rej)=>{
  mergeChecks++;if(rej){reject++;return}
  let f=hist(w);if(!equality(f)){assert(C===q-f.length-1,'excluded upper');add(constructed,f,w)}
 });
 contents(q,f=>{
  let key=f.join(',');assert(best.has(key),'primitive existence');
  assert((best.get(key)===q-f.length)===equality(f),'supplier equality');
  if(equality(f))return;
  excludedHist++;let A=lit.get(key)||new Set(),B=constructed.get(key)||new Set();
  assert(A.size===B.size&&[...A].every(x=>B.has(x)),'canonical mismatch '+key);
  assert((A.size>0)===(best.get(key)===q-f.length-1),'one loss existence');
  oneLossClasses+=A.size;
 })
}
// Independent binary enumeration by rotating bit masks and measuring zero runs.
let binaryWords=0,binaryContents=0,gcd2=0;
for(let q=2;q<=18;q++){
 let full=(1<<q)-1, best=new Map();
 for(let x=1;x<full;x++){
  if(x&1)continue; // every content up to exchanging the labels has a rotation/complement here
  binaryWords++;let z=x,a=0;while(z){z&=z-1;a++}
  let d=gcd(a,q-a);if(d===1)continue;
  let max=0,primitive=true;
  for(let s=1;s<=q/2;s++){
   let y=((x<<s)|(x>>(q-s)))&full,D=x^y;if(!D){primitive=false;break}
   let run=0;for(let i=0;i<2*q;i++){if((D>>(i%q))&1)run=0;else{run++;max=Math.max(max,run)}}
  }
  if(primitive){let k=Math.min(a,q-a);best.set(k,Math.max(best.get(k)??-1,max))}
 }
 for(let a=1;a<=q/2;a++){let d=gcd(a,q-a);if(d===1)continue;
  binaryContents++;if(d===2)gcd2++;
  assert(best.has(a),'binary existence');assert((best.get(a)===q-3)===(d===2),'binary gcd result');
  if(d>2)assert(best.get(a)<=q-4,'strict drop');
 }
}
console.log(JSON.stringify({literal,primitive,excludedHist,oneLossClasses,mergeChecks,reject,binaryWords,binaryContents,gcd2}));
