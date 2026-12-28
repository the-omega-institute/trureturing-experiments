// Independent bipartite complement-transform and lifted odd-walk decision controls.
const assert=(b,m)=>{if(!b)throw Error(m)},rand=(()=>{let x=7219;return()=>x=(Math.imul(x,1664525)+1013904223)>>>0})();
let panels=0,cuts=0,edges=0,cycleChecks=0,decisions=0;
for(let j=0;j<700;j++){let n=4+rand()%5,a=2+rand()%(n-3),E=[];for(let i=0;i<a;i++)for(let k=a;k<n;k++)if((rand()>>>24)<190)E.push([i,k]);let adj=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{adj[u].push([v,i]);adj[v].push([u,i])});
let B=((1<<n)-1)^((1<<a)-1),P=Array.from({length:5},()=>rand()%(1<<n)),Q=Array.from({length:3},()=>rand()%(1<<n)),cut=(x,u,v)=>((x>>u)^(x>>v))&1;
for(const [u,v] of E){let s=P.reduce((d,x)=>d+cut(x,u,v),0)-Q.reduce((d,x)=>d+cut(x,u,v),0),p=P.reduce((d,x)=>d+cut(x,u,v),0)+Q.reduce((d,x)=>d+cut(x^B,u,v),0);assert(p===s+Q.length,"bipartite complement");edges++}cuts+=P.length+Q.length;
let D=24,t=rand()%7,y=E.map(()=>rand()%(D+1)); // arbitrary rational y in [0,1]
let violation=false;
function dfs(origin,u,seen,es){for(const [v,e] of adj[u]){if(v===origin&&es.length>=3){if(es[0]>=e)continue;let cyc=es.concat(e),dp=[0,Infinity];for(const k of cyc)dp=[Math.min(dp[0]+y[k],dp[1]+D-y[k]),Math.min(dp[1]+y[k],dp[0]+D-y[k])];if(dp[1]<D)violation=true;cycleChecks++}else if(v>origin&&!(seen&(1<<v)))dfs(origin,v,seen|(1<<v),es.concat(e))}}
for(let v=0;v<n;v++)dfs(v,v,1<<v,[]);
let shortest=false;for(let v=0;v<n;v++){let dist=Array(2*n).fill(Infinity),done=Array(2*n).fill(false);dist[2*v]=0;for(let it=0;it<2*n;it++){let z=-1;for(let i=0;i<2*n;i++)if(!done[i]&&(z<0||dist[i]<dist[z]))z=i;if(z<0||!Number.isFinite(dist[z]))break;done[z]=true;let u=z>>1,p=z&1;for(const [w,e] of adj[u]){let z0=2*w+p,z1=2*w+(p^1);dist[z0]=Math.min(dist[z0],dist[z]+y[e]);dist[z1]=Math.min(dist[z1],dist[z]+D-y[e]);}}if(dist[2*v+1]<D)shortest=true}
assert(violation===shortest,"odd-walk decision");decisions++;panels++}
console.log(JSON.stringify({panels,cuts,edges,cycleChecks,decisions}));