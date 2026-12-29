// RT exact finite five-axis price-order certificates; no numeric approximations.
// independent angle and support enumeration
(()=>{
// Independent sign-panel feasibility via integer difference constraints
// and balanced residual supports via closed-semicircle witnesses.
const M=5, pairs=[];for(let i=0;i<M;i++)for(let j=i+1;j<M;j++)pairs.push([i,j]);
function assert(x,m){if(!x)throw Error(m)}
let feasible=new Set(),tested=0;
for(let code=0;code<3**pairs.length;code++){
 let v=code,id="",edges=[];
 // y_j-y_i<=w, scaled by 5. Strict unit bounds are tightened by 1.
 for(let i=0;i<4;i++)edges.push([i+1,i,-1]);
 edges.push([0,4,9]);
 for(let [i,j] of pairs){
   const s=v%3-1;v=Math.floor(v/3);id+=s<0?"-":String(s);
   if(s>=0)edges.push([i,j,s===0?5:4]);
   if(s<=0)edges.push([j,i,s===0?-5:-6]);
 }
 const dist=Array(5).fill(0);let changed=false;
 for(let k=0;k<5;k++){
   changed=false;
   for(let [i,j,w] of edges)if(dist[j]>dist[i]+w){dist[j]=dist[i]+w;changed=true}
   if(!changed)break;
 }
 tested++;
 if(changed)continue;
 const a=dist.map(z=>z-dist[0]);
 assert(a[0]===0&&a[4]<10&&a.every((x,i)=>i===0||a[i-1]<x),"valid grid representative");
 assert(pairs.every(([i,j],p)=>Math.sign(5-(a[j]-a[i]))===(id[p]==="-"?-1:Number(id[p]))),"representative signs");
 feasible.add(id);
}
let grid=new Set();
for(let a=1;a<10;a++)for(let b=a+1;b<10;b++)for(let c=b+1;c<10;c++)for(let d=c+1;d<10;d++){
 const x=[0,a,b,c,d];grid.add(pairs.map(([i,j])=>x[j]-x[i]>5?"-":x[j]-x[i]===5?"0":"1").join(""));
}
assert(feasible.size===41&&grid.size===41&&[...feasible].every(x=>grid.has(x)),"independent complete sign panels");
let residual=0,counts={3:0,4:0,5:0};
for(let mask=0;mask<1024;mask++){
 const ray=Array.from({length:10},(_,i)=>i).filter(i=>mask>>i&1),n=ray.length;
 if(n<3||ray.some(i=>mask>>((i+5)%10)&1))continue;
 // Check each ray as candidate endpoint of a closed half-circle using
 // signed cyclic offset; if any covers all support, balance impossible.
 const closed=ray.some(i=>ray.every(j=>(j-i+10)%10<=5));
 if(!closed){residual++;counts[n]++}
}
assert(residual===82&&counts[3]===20&&counts[4]===40&&counts[5]===22,"independent support counts");
console.log(JSON.stringify({testedSignAssignments:tested,feasibleAngularPanels:feasible.size,strict:[...feasible].filter(s=>!s.includes("0")).length,orthogonality:[...feasible].filter(s=>s.includes("0")).length,residual,counts,panels:[...feasible].sort()}));

})();

// no-copy exact order certificate
(()=>{
// Exact finite five-axis price-order obstruction certificate.
// Ray labels 0..4 and their antipodes 5..9; angle grid represents sign only.
const N=10, M=5;
function assert(x,m){if(!x)throw Error(m)}
const anglePatterns=new Map();
for(let a=1;a<10;a++)for(let b=a+1;b<10;b++)for(let c=b+1;c<10;c++)for(let d=c+1;d<10;d++){
 const p=[0,a,b,c,d],S=Array.from({length:5},()=>Array(5).fill(1));
 let id="";
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
   const s=Math.sign(5-(p[j]-p[i]));S[i][j]=S[j][i]=s;id+=s<0?"-":String(s)
 }
 anglePatterns.set(id,S);
}
assert(anglePatterns.size===41,"angular panel count");
const supports=[];
for(let code=0;code<3**5;code++){
 let x=code,ids=[];
 for(let i=0;i<5;i++){let a=x%3;x=Math.floor(x/3);if(a)ids.push(i+(a===2?5:0))}
 ids.sort((a,b)=>a-b);
 if(ids.length>=3&&ids.every((v,i)=>(ids[(i+1)%ids.length]-v+10)%10<5))supports.push(ids)
}
assert(supports.length===82,"residual balanced support count");
assert([3,4,5].every((n,i)=>supports.filter(x=>x.length===n).length===[20,40,22][i]),"support histogram");
const fact=[1];for(let n=1;n<=10;n++)fact.push(fact[n-1]*n);
function solve(id,S){
 const sign=(a,b)=>S[a%5][b%5]*((a<5)===(b<5)?1:-1);
 const pairMasks=Array.from({length:10},()=>Array(10).fill(0n));
 for(let i=0;i<supports.length;i++){
  const bit=1n<<BigInt(i),p=supports[i];
  for(let a of p)for(let b of p)if(a!==b)pairMasks[a][b]|=bit;
 }
 // Only nonorthogonal strict pairs force a residual atom. Positive pairs
 // always strict, and one of the two opposite negative pairs must be strict.
 const required=[];
 for(let a=0;a<10;a++)for(let b=a+1;b<10;b++)
  if(a%5!==b%5&&sign(a,b)>0)required.push(pairMasks[a][b]);
 for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)if(sign(a,b)!==0){
  const x=sign(a,b)>0?b+5:b,y=(x+5)%10;
  assert(sign(a,x)===-1&&sign(a+5,y)===-1,"negative reciprocal sign pair");
  required.push(pairMasks[a][x]|pairMasks[a+5][y]);
 }
 assert(required.every(x=>x!==0n),"all strict pair classes have a geometrically balanced candidate");
 // A total price order gives the reverse weak gauge order on each true atom.
 // For each ordered triple, outer C=C_left*C_right/t. Thus the outer sign
 // cannot fall below either inner sign; two nonnegative dot signs force
 // a positive outer dot.
 const forbidden=Array.from({length:10},()=>Array.from({length:10},()=>Array(10).fill(0n)));
 for(let i=0;i<supports.length;i++){
  const p=supports[i],bit=1n<<BigInt(i);
  for(let a of p)for(let b of p)if(a!==b)for(let c of p)if(a!==c&&b!==c){
   const l=sign(a,b),r=sign(b,c),o=sign(a,c);
   if(o<Math.max(l,r)||(l>=0&&r>=0&&o<=0))forbidden[a][b][c]|=bit;
  }
 }
 let prefix=[],nodes=0,prunes=0,covered=0,solutions=0;
 function dfs(used,alive){
  nodes++;
  if(used===1023){solutions++;return}
  for(let k=0;k<10;k++)if(!(used>>k&1)){
   // Simultaneous reversal of all five oriented signs maps the problem
   // to itself, so choose 0 before 5; no physical symmetry assumption.
   if(k===5&&!(used&1))continue;
   let bad=0n;
   for(let i=0;i<prefix.length;i++)for(let j=i+1;j<prefix.length;j++)bad|=forbidden[prefix[i]][prefix[j]][k];
   const next=alive&~bad, usedNext=used|1<<k;
   if(next!==alive&&required.some(mask=>(mask&next)===0n)){
    prunes++;
    // Exact count of all full permutations extending this disjoint dead
    // prefix, retaining the 0-before-5 convention.
    const rem=10-prefix.length-1;
    covered+=fact[rem]/((usedNext&1)===0?2:1);
    continue;
   }
   prefix.push(k);dfs(usedNext,next);prefix.pop();
  }
 }
 dfs(0,(1n<<BigInt(supports.length))-1n);
 assert(solutions===0,"surviving full price order "+id);
 assert(covered===fact[10]/2,"exact price permutation coverage "+id);
 return {id,nodes,prunes,covered,solutions};
}
const rows=[...anglePatterns].map(([id,S])=>solve(id,S));
assert(rows.filter(x=>!x.id.includes("0")).length===16,"strict panels");
const total=key=>rows.reduce((sum,x)=>sum+x[key],0);
console.log(JSON.stringify({angularPanels:rows.length,strict:16,orthogonality:25,balancedSupports:supports.length,orderedSearchNodes:total("nodes"),deadPrefixes:total("prunes"),coveredPriceOrders:total("covered"),survivors:total("solutions"),rows}));

})();

// independent one-duplicate label-support enumeration
(()=>{
// Independent enumeration of duplicate-case candidate supports.
// One extra copy of ray 0, label 10. Enumerate literal label subsets.
const patterns=new Map();
for(let a=1;a<10;a++)for(let b=a+1;b<10;b++)for(let c=b+1;c<10;c++)for(let d=c+1;d<10;d++){const p=[0,a,b,c,d],S=Array.from({length:5},()=>Array(5).fill(1));let id="";
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){let s=Math.sign(5-(p[j]-p[i]));S[i][j]=S[j][i]=s;id+=s<0?"-":String(s)}patterns.set(id,S)}
let panels=0,candidateChecks=0,duplicateSupports=0,initialEmpty=0,min=1000,max=0;
const rows=[];
for(let [id,S] of patterns){
 const ray=i=>i===10?0:i;
 const sign=(i,j)=>{let a=ray(i),b=ray(j);return S[a%5][b%5]*((a<5)===(b<5)?1:-1)};
 const literal=[];
 for(let mask=0;mask<2048;mask++){
  let p=Array.from({length:11},(_,i)=>i).filter(i=>mask>>i&1),r=[...new Set(p.map(ray))];
  if(r.length<3||r.some(i=>r.includes((i+5)%10))||r.some(i=>r.every(j=>(j-i+10)%10<=5)))continue;
  if(p.includes(0)&&p.includes(10)){
   let other=p.filter(i=>i!==0&&i!==10);
   if(other.length!==2||other.some(i=>sign(0,i)>=0)||sign(other[0],other[1])>=0)continue;
  }
  literal.push(mask);
 }
 let generated=[];
 for(let code=0;code<3**5;code++){
   let z=code,r=[];for(let i=0;i<5;i++){let a=z%3;z=Math.floor(z/3);if(a)r.push(i+(a===2?5:0))}
   r.sort((a,b)=>a-b);if(r.length<3||!r.every((v,i)=>(r[(i+1)%r.length]-v+10)%10<5))continue;
   const mask=r.reduce((s,i)=>s|(1<<i),0);generated.push(mask);
   if(r.includes(0)){
     generated.push((mask&~1)|(1<<10));
     if(r.length===3){const [i,j]=r.filter(x=>x!==0);if(sign(0,i)<0&&sign(0,j)<0&&sign(i,j)<0)generated.push(mask|(1<<10))}
   }
 }
 literal.sort((a,b)=>a-b);generated.sort((a,b)=>a-b);
 if(literal.length!==generated.length||literal.some((x,i)=>x!==generated[i]))throw Error("different literal supports "+id);
 panels++;candidateChecks+=2048;min=Math.min(min,literal.length);max=Math.max(max,literal.length);
 const dup=literal.filter(m=>(m&1)&&(m&(1<<10))).length;duplicateSupports+=dup;if(!dup)initialEmpty++;
 rows.push({id,supports:literal.length,duplicateSupports:dup});
}
if(initialEmpty!==14)throw Error("unexpected initial empty count");
console.log(JSON.stringify({panels,candidateChecks,duplicateSupports,initialEmpty,min,max,rows}));

})();

// one-duplicate exact order certificate
(()=>{
// Exact finite five-axis, one repeated signed label price-order certificate.
const base=[];
for(let c=0;c<3**5;c++){let v=c,p=[];for(let i=0;i<5;i++){let a=v%3;v=Math.floor(v/3);if(a)p.push(i+(a===2?5:0))}
 p.sort((a,b)=>a-b);if(p.length>=3&&p.every((v,i)=>(p[(i+1)%p.length]-v+10)%10<5))base.push(p)}
const patterns=new Map();
for(let a=1;a<10;a++)for(let b=a+1;b<10;b++)for(let c=b+1;c<10;c++)for(let d=c+1;d<10;d++){const p=[0,a,b,c,d],S=Array.from({length:5},()=>Array(5).fill(1));let id="";
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){let s=Math.sign(5-(p[j]-p[i]));S[i][j]=S[j][i]=s;id+=s<0?"-":String(s)}patterns.set(id,S)}
if(patterns.size!==41||base.length!==82)throw Error("angular/support counts");
function solve11(S){
 const fact=[1];for(let n=1;n<=11;n++)fact.push(fact[n-1]*n);
 const ray=i=>i===10?0:i;
 const sig=(i,j)=>{let a=ray(i),b=ray(j);return S[a%5][b%5]*((a<5)===(b<5)?1:-1)};
 const supports=[];for(let p of base){supports.push(p);if(p.includes(0)){supports.push(p.map(x=>x===0?10:x));if(p.length===3&&p.filter(x=>x!==0).every(x=>sig(0,x)<0)){let oth=p.filter(x=>x!==0);if(sig(oth[0],oth[1])<0)supports.push([...p,10]);}}}
 const masks=Array.from({length:11},()=>Array(11).fill(0n));for(let i=0;i<supports.length;i++)for(let a of supports[i])for(let b of supports[i])if(a!==b)masks[a][b]|=1n<<BigInt(i);
 const edges=[];
 for(let i=0;i<11;i++)for(let j=i+1;j<11;j++)if((ray(i)%5!==ray(j)%5&&sig(i,j)>0)||(i===0&&j===10))edges.push(masks[i][j]);
 for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)if(sig(a,b)!==0){
  let x=sig(a,b)>0?b+5:b,y=(x+5)%10;
  edges.push(masks[a][x]|masks[a+5][y]);
  if(a===0)edges.push(masks[10][x]|masks[a+5][y]);
 }
 if(edges.some(e=>!e))return {nodes:0,prunes:1,covered:fact[11]/2,solutions:0,supportCount:supports.length,initialEmpty:true};
 const bad=Array.from({length:11},()=>Array.from({length:11},()=>Array(11).fill(0n)));
 for(let i=0;i<supports.length;i++)for(let a of supports[i])for(let b of supports[i])if(a!==b)for(let c of supports[i])if(c!==a&&c!==b){
  let l=sig(a,b),r=sig(b,c),o=sig(a,c);if(o<Math.max(l,r)||(l>=0&&r>=0&&o<=0))bad[a][b][c]|=1n<<BigInt(i)
 }
 let path=[],solutions=0,nodes=0,prunes=0,covered=0;
 function dfs(used,alive){
  nodes++;if(used===2047){solutions++;return}
  for(let k=0;k<11;k++)if(!(used>>k&1)){
   // Interchange duplicate labels 0,10.
   if(k===10&&!(used&1))continue;
   let dead=0n;for(let i=0;i<path.length;i++)for(let j=i+1;j<path.length;j++)dead|=bad[path[i]][path[j]][k];
   let next=alive&~dead;
   if(next!==alive&&edges.some(e=>!(e&next))){prunes++;const usedNext=used|1<<k;covered+=fact[11-path.length-1]/((usedNext&1)===0?2:1);continue}
   path.push(k);dfs(used|1<<k,next);path.pop()
  }
  return
 }
 dfs(0,(1n<<BigInt(supports.length))-1n);if(solutions!==0||covered!==fact[11]/2)throw Error("not excluded");return {nodes,prunes,covered,solutions,supportCount:supports.length,initialEmpty:false}
}
const rows=[...patterns].map(([id,S])=>({id,...solve11(S)}));const sum=k=>rows.reduce((a,x)=>a+x[k],0);
console.log(JSON.stringify({panels:rows.length,initialEmpty:rows.filter(x=>x.initialEmpty).length,nodes:sum("nodes"),deadPrefixes:sum("prunes"),covered:sum("covered"),survivors:sum("solutions"),rows}));

})();
