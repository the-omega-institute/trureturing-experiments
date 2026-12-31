// Exact arbitrary nested SP lower endpoints, raw convex DP, and half-grid knot checks.
const E="e",S=(a,b)=>["s",a,b],P=(a,b)=>["p",a,b];
const profiles=[P(S(P(E,S(E,E)),P(E,S(E,E))),E),P(S(P(S(E,E),S(E,E)),E),S(P(E,S(E,E)),E)),S(P(E,S(E,E)),P(S(E,E),S(E,E))),P(S(P(E,S(E,E)),E),S(E,P(E,S(E,E)))),P(S(P(S(E,E),S(E,E)),P(E,S(E,E))),E)];
function graph(tree){let n=2,edges=[];const make=(t,u,w)=>{if(t===E){let j=edges.length;edges.push([u,w]);return {u,w,j}}let [type,a,b]=t,v=type==="s"?n++:null;return {u,w,v,type,A:make(a,u,v===null?w:v),B:make(b,v===null?u:v,w)}};let root=make(tree,0,1);return {n,edges,root}}
const results=[];
for(let tree of profiles){
 let {n,edges,root}=graph(tree);if(n>9)continue;
 let reports={n,m:edges.length,tables:0,fibres:0,integerPanels:0,halfGridKnots:0,nodes:0,relaxWins:0,rawNegative:0};
 for(let N=0;N<=(n<=6?3:2);N++){
 let map=new Map();
 function go(rows,start){if(rows.length===N){reports.tables++;let a=Array.from({length:n},(_,i)=>rows.reduce((z,r)=>z+((r>>i)&1),0)),e=edges.map(([i,j])=>rows.reduce((z,r)=>z+((r>>i)&1)*((r>>j)&1),0)),x=rows.reduce((z,r)=>z+(r&1)*((r>>1)&1),0),key=[...a,...e].join(','),zero=rows.filter(r=>!r).length,p=map.get(key);if(!p){p={a,e,by:new Map()};map.set(key,p)}p.by.set(x,Math.min(p.by.get(x)??Infinity,zero));return}for(let r=start;r<(1<<n);r++)go([...rows,r],r)}
 go([],0);
 for(let {a,e,by} of map.values()){
 reports.fibres++;
 function dp(node,d){
  reports.nodes++;let A=a[node.u]*d,C=a[node.w]*d,T=N*d;
  if(node.j!==undefined){let x=e[node.j]*d;return new Map([[x,T-A-C+x]])}
  let L=dp(node.A,d),R=dp(node.B,d),out=new Map();
  if(node.type==="p"){for(let [x,l] of L)if(R.has(x))out.set(x,l+R.get(x)-(T-A-C+x));return out}
  let B=a[node.v]*d;
  for(let x=Math.max(0,A+C-T);x<=Math.min(A,C);x++){
   let raw=Infinity,actual=Infinity;
   for(let [y,l] of L)for(let [z,r] of R)if(x+y-z<=A&&x+z-y<=C&&y+z-x<=B){
    let q=l+r+B-T+Math.max(0,x-y,x-z);raw=Math.min(raw,q);
    if(x+y+z>=A+B+C-T)actual=Math.min(actual,q)
   }
   if(actual<Infinity){if(Math.max(0,raw)!==Math.max(0,actual))throw Error("relax discrepancy");if(raw<actual)reports.relaxWins++;if(raw<0)reports.rawNegative++;out.set(x,raw)}
  }return out
 }
 let dp1=dp(root,1),dp2=dp(root,2);if(dp1.size!==by.size)throw Error("domain");for(let [x,l] of dp1){reports.integerPanels++;if(Math.max(0,l)!==by.get(x)||dp2.get(2*x)!==2*l)throw Error(JSON.stringify({tree,a,e,x,l,actual:by.get(x)}));if(dp1.has(x+1)){reports.halfGridKnots++;if(dp2.get(2*x+1)!==l+dp1.get(x+1))throw Error("half-grid breakpoint")}}
 }
 }
 results.push(reports)
}
console.log(JSON.stringify(results));
