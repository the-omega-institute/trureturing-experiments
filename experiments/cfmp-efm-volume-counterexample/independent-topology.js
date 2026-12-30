const K=(...xs)=>xs.join(","), S=[0,1,2,3];
const edges=S.flatMap(a=>S.filter(b=>b>a).map(b=>[a,b]));
function assert(c,msg){if(!c)throw Error(msg)}
function audit(k,d){
const R=[];for(let i=0;i<k;i++){const a=2*i,b=a+1; R.push([a,1,b,1,[0,1,3,2]],[a,2,b,2,[0,3,2,1]],[a,3,b,3,[0,2,1,3]],[b,0,(a+2)%(2*k),0,i===k-1?[0,1,3,2]:[0,2,1,3]])}
const n=2*k*d,g={},L=[];
for(let i=0;i<R.length;i++){let [t,f,u,h,p]=R[i], z=i===R.length-1?1:0;
assert(p[f]===h && new Set(p).size===4,"permutation");
assert(edges.filter(([a,b])=>p[a]>p[b]).length%2===1,"orientation");
let q=S.map(j=>p.indexOf(j));
for(let s=0;s<d;s++){let j=t*d+s,k=u*d+(s+z)%d;
assert(!g[K(j,f)]&&!g[K(k,h)],"double face");
g[K(j,f)]=[k,h,p,z];g[K(k,h)]=[j,f,q,-z];L.push([j,f,k,h,p])}}
assert(Object.keys(g).length===4*n,"all faces");
let seen=new Set([0]);for(let t of seen)for(let f of S)seen.add(g[K(t,f)][0]);
assert(seen.size===n,"connected total");
let eSet=new Set,cycles=[];
for(let t=0;t<n;t++)for(let [a,b] of edges){let key=K(t,a,b);if(eSet.has(key))continue;
let f=S.find(f=>f!==a&&f!==b), start=K(t,a,b,f),i=t,x=a,y=b,q=f,wind=0,steps=0,states=[];
while(true){let E=K(i,Math.min(x,y),Math.max(x,y));
assert(!eSet.has(E),"edge circuit revisits local edge/reversal");eSet.add(E);
states.push([i,x,y,q]);steps++;let [j,h,p,z]=g[K(i,q)];wind+=z;
x=p[x];y=p[y];i=j;q=S.find(f=>f!==x&&f!==y&&f!==h);
if(K(i,x,y,q)===start)break;
assert(steps<=6*n,"cycle failed");}
cycles.push({length:steps,wind,representatives:states})}
assert(eSet.size===6*n,"edge coverage");
function DSU(){let P=new Map;function root(k){if(!P.has(k))P.set(k,k);if(P.get(k)!==k)P.set(k,root(P.get(k)));return P.get(k)}return {root,join(a,b){P.set(root(a),root(b))}}}
let face=DSU(),point=DSU(),side=DSU();
for(let t=0;t<n;t++)for(let v of S){face.root(K(t,v));for(let w of S.filter(w=>w!==v)){point.root(K(t,v,w));side.root(K(t,v,w))}}
for(let [t,f,u,h,p] of L)for(let v of S.filter(v=>v!==f)){
face.join(K(t,v),K(u,p[v]));side.join(K(t,v,f),K(u,p[v],h));
for(let w of S.filter(w=>w!==f&&w!==v))point.join(K(t,v,w),K(u,p[v],p[w]));}
let links={};for(let t=0;t<n;t++)for(let v of S){let k=face.root(K(t,v)),q=links[k]??={F:0,E:new Set,V:new Set,baseVertices:new Set,members:[]};q.F++;q.members.push([t,v]);q.baseVertices.add(Math.floor(t/d)+","+v);for(let w of S.filter(w=>w!==v)){q.E.add(side.root(K(t,v,w)));q.V.add(point.root(K(t,v,w)))}}
let res=Object.values(links).map(q=>({F:q.F,E:q.E.size,V:q.V.size,chi:q.F-q.E.size+q.V.size,base:[...q.baseVertices],members:q.members}));
assert(res.every(x=>x.E===3*x.F/2),"paired triangle sides");
return {n,cycleLengths:cycles.map(c=>c.length),cycleWinds:cycles.map(c=>c.wind),cycles,res}
}
for(let k=2;k<=32;k+=2)for(let d of [1,3]){let out=audit(k,d), high=out.res.find(r=>r.chi<0); assert(out.res.length===d*k+1&&out.res.filter(r=>r.chi===0).length===d*k,"boundary count"); assert(high.chi===d*(2-2*k),"genus"); assert(out.cycleLengths.filter(j=>j===6*k).length===d&&out.cycleLengths.filter(j=>j===6).length===d*k,"edges"); assert(out.cycleWinds.every(q=>q%3===0),"voltage"); console.log(JSON.stringify({k,d,chi:high.chi,cuspCount:d*k,compactEdgeCounts:d}))}
