// Exact entire integer target scalar fibre on nested series-parallel networks.
const E="e",S=(a,b)=>["s",a,b],P=(a,b)=>["p",a,b],profiles=[P(S(P(E,S(E,E)),P(E,S(E,E))),E),P(S(P(S(E,E),S(E,E)),E),S(P(E,S(E,E)),E)),S(P(E,S(E,E)),P(S(E,E),S(E,E))),P(S(P(E,S(E,E)),E),S(E,P(E,S(E,E)))),P(S(P(S(E,E),S(E,E)),P(E,S(E,E))),E)];
function graph(tree){let n=2,edges=[];const make=(t,u,w)=>{if(t===E){let j=edges.length;edges.push([u,w]);return {u,w,j}}let [type,a,b]=t,v=type==="s"?n++:null;return {u,w,v,type,A:make(a,u,v===null?w:v),B:make(b,v===null?u:v,w)}};return {root:make(tree,0,1),get n(){return n},edges}}
function mask(l,h){let s=0;for(let i=l;i<=h;i++)s|=1<<i;return s}
let result=[];
for(let tree of profiles){let g=graph(tree),{root,n,edges}=g,stats={n,tables:0,fibres:0,panels:0,pairs:0,lipschitz:0};
for(let N=0;N<=(n<=6?3:2);N++){
 let map=new Map();function go(rows,start){if(rows.length===N){stats.tables++;let a=Array.from({length:n},(_,i)=>rows.reduce((z,r)=>z+((r>>i)&1),0)),e=edges.map(([i,j])=>rows.reduce((z,r)=>z+((r>>i)&1)*((r>>j)&1),0)),x=rows.reduce((z,r)=>z+(r&1)*((r>>1)&1),0),key=[...a,...e].join(','),zero=rows.filter(r=>!r).length,p=map.get(key);if(!p){p={a,e,by:new Map()};map.set(key,p)}p.by.set(x,(p.by.get(x)||0)|(1<<zero));return}for(let r=start;r<(1<<n);r++)go([...rows,r],r)}go([],0);
 for(let {a,e,by} of map.values()){stats.fibres++;
 function dp(t){let A=a[t.u],C=a[t.w],out=new Map();if(t.j!==undefined){let x=e[t.j],b=N-A-C+x;return new Map([[x,[b,b]]])}
 let L=dp(t.A),R=dp(t.B);
 if(t.type==="p"){for(let [x,[l,u]] of L)if(R.has(x)){let [l2,u2]=R.get(x),b=N-A-C+x;out.set(x,[Math.max(0,l+l2-b),Math.min(u,u2)])}}
 else {let B=a[t.v],K=N-A-B-C;for(let x=Math.max(0,A+C-N);x<=Math.min(A,C);x++){let lo=Infinity,hi=-Infinity,union=0;for(let [y,[l,u]] of L)for(let [z,[l2,u2]] of R){if(x+y-z>A||x+z-y>C||y+z-x>B||x+y+z< -K)continue;
 let tl=Math.max(0,K+x+y,K+x+z,K+y+z),tu=Math.min(K+x+y+z,K+A+z,K+C+y,K+B+x),s1=N-A-B+y,s2=N-B-C+z,mn=Math.max(0,l+l2-s1-s2+tl),mx=Math.min(u,u2,tu);if(mn>mx)throw Error("empty conditional interval");lo=Math.min(lo,mn);hi=Math.max(hi,mx);union|=mask(mn,mx);stats.pairs++}
 if(lo<Infinity){if(union!==mask(lo,hi))throw Error("hole");out.set(x,[lo,hi])}
 }}
 for(let [x,[l,u]] of out)if(out.has(x+1)){if(Math.abs(u-out.get(x+1)[1])>1)throw Error("lip");stats.lipschitz++}return out}
 let D=dp(root),global=0,min=Infinity,max=-Infinity;if(D.size!==by.size)throw Error("domain");for(let [x,[l,h]] of D){stats.panels++;let m=mask(l,h);if(m!==by.get(x))throw Error("actual fibre");global|=m;min=Math.min(min,l);max=Math.max(max,h)}if(global!==mask(min,max))throw Error("global hole");
 }
}result.push(stats)}console.log(JSON.stringify(result));
