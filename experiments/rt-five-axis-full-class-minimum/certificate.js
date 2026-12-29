// Exact arbitrary-multiplicity five-axis reciprocal price-order certificate.
// No numerical angle or gauge approximation.
function assert(x,m){if(!x)throw Error(m)}
const patterns=new Map();
for(let a=1;a<10;a++)for(let b=a+1;b<10;b++)for(let c=b+1;c<10;c++)for(let d=c+1;d<10;d++){
 const p=[0,a,b,c,d],S=Array.from({length:5},()=>Array(5).fill(1));let id="";
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){const s=Math.sign(5-(p[j]-p[i]));S[i][j]=S[j][i]=s;id+=s<0?"-":String(s)}
 patterns.set(id,S)
}
const base=[];
for(let c=0;c<3**5;c++){let v=c,p=[];for(let i=0;i<5;i++){let a=v%3;v=Math.floor(v/3);if(a)p.push(i+(a===2?5:0))}
 p.sort((a,b)=>a-b);if(p.length>=3&&p.every((v,i)=>(p[(i+1)%p.length]-v+10)%10<5))base.push(p)}
assert(patterns.size===41&&base.length===82,"angular/support panel counts");
const fact=[1];for(let n=1;n<=10;n++)fact.push(fact[n-1]*n);
function solveFloorSingleton(S,F){
 const dot=(i,j)=>i===j?1:S[i%5][j%5]*((i<5)===(j<5)?1:-1);
 const sg=(i,j)=>F[i][j]?-2:dot(i,j);
 const req=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(i%5!==j%5&&sg(i,j)!==-2&&dot(i,j)!==0)req.push([i,j]);
 const eligible=Array(10).fill(false),dupOrders=[];
 for(let p of base)if(p.length===3)for(let a of p){let [u,v]=p.filter(x=>x!==a);if(sg(a,u)===-1&&sg(a,v)===-1&&sg(u,v)===-2){dupOrders.push([a,u,v,a],[a,v,u,a]);eligible[a]=true}}
 const atomOrders=dupOrders.slice();
 const allowed=(l,r,o)=>!(o<Math.max(l,r)||(l>=0&&r>=0&&o<=0)||(l===-2&&o!==r)||(r===-2&&o!==l));
 const perms=(p,a)=>{if(!p.length){atomOrders.push(a);return}for(let j=0;j<p.length;j++){const k=p[j];let good=true;for(let x=0;x<a.length;x++)for(let y=x+1;y<a.length;y++)if(!allowed(sg(a[x],a[y]),sg(a[y],k),sg(a[x],k)))good=false;if(good)perms(p.filter((_,i)=>i!==j),[...a,k])}};
 for(let p of base)perms(p,[]);
 const alternatives=req.map(([s,t])=>{let set=new Map();for(let o of atomOrders){if(!o.includes(s)||!o.includes(t))continue;let anchors=Array(10).fill(-1);for(let i=0;i<o.length;i++){let k=o[i];if((k===s||k===t||!eligible[k])&&anchors[k]<0)anchors[k]=i}
 let masks=Array(10).fill(0);for(let k=0;k<10;k++)if(anchors[k]>=0){for(let i=0;i<anchors[k];i++)if(o[i]!==k)masks[k]|=1<<o[i]}
 // Every selected / singleton anchor has its actual price min; even non-anchor minimum must precede an anchor if its actual copy precedes.
 set.set(masks.join(","),masks)}
 let arr=[...set.values()];return arr.filter((a,i)=>!arr.some((b,j)=>i!==j&&b.every((v,k)=>(a[k]&v)===v)&&b.some((v,k)=>v!==a[k])))});
 if(alternatives.some(x=>!x.length))return {nodes:0,prunes:1,covered:fact[10],solutions:0,initialEmpty:true,dupEligible:eligible.filter(Boolean).length,atomOrders:atomOrders.length};
 let path=[],nodes=0,prunes=0,covered=0,solutions=0;
 function dfs(used,alive){nodes++;if(used===1023){solutions++;return}
 for(let k=0;k<10;k++)if(!(used>>k&1)){let next=[],ok=true;for(let ar of alive){let v=ar.filter(a=>(a[k]&used)===a[k]);if(!v.length){ok=false;break}next.push(v)}if(!ok){prunes++;covered+=fact[10-path.length-1];continue}path.push(k);dfs(used|1<<k,next);path.pop()}return}
 dfs(0,alternatives);assert(solutions===0&&covered===fact[10],"exact class-minimum order coverage");return {nodes,prunes,covered,solutions,initialEmpty:false,dupEligible:eligible.filter(Boolean).length,atomOrders:atomOrders.length,altCount:alternatives.reduce((a,x)=>a+x.length,0)}
}
const rows=[];
for(let [id,S] of patterns){
 const dot=(i,j)=>i===j?1:S[i%5][j%5]*((i<5)===(j<5)?1:-1);
 const eligible=[];
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(dot(i,j)!==0){
  const b=dot(i,j)>0?j+5:j,d=Math.abs(i-(b+5)%10);
  if(d===1||d===9)eligible.push([[i,b],[i+5,(b+5)%10]])
 }
 const results=[];
 for(let code=0;code<3**eligible.length;code++){
  let c=code,F=Array.from({length:10},()=>Array(10).fill(false));
  for(let e of eligible){let z=c%3;c=Math.floor(c/3);if(z){let [i,j]=e[z-1];F[i][j]=F[j][i]=true}}
  results.push(solveFloorSingleton(S,F))
 }
 const sum=k=>results.reduce((a,x)=>a+(x[k]||0),0);
 rows.push({id,eligible:eligible.length,floorPanels:results.length,initialEmpty:results.filter(x=>x.initialEmpty).length,nodes:sum("nodes"),deadPrefixes:sum("prunes"),covered:sum("covered"),survivors:sum("solutions"),dupEligibleSum:sum("dupEligible"),atomOrders:sum("atomOrders")});
}
const total=k=>rows.reduce((a,x)=>a+x[k],0);
assert(total("floorPanels")===8343&&total("survivors")===0&&total("covered")===8343*fact[10],"full exhaustive coverage");
console.log(JSON.stringify({angularPanels:rows.length,floorPanels:total("floorPanels"),initialEmpty:total("initialEmpty"),orderedNodes:total("nodes"),deadPrefixes:total("deadPrefixes"),coveredMinOrders:total("covered"),survivors:total("survivors"),dupEligibleSum:total("dupEligibleSum"),atomOrders:total("atomOrders"),rows}));
