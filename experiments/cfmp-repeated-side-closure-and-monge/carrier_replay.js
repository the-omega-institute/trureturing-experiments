const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b));
function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p]))}
const P=perms([0,1,2,3]),Pedge=P.map(q=>E.map(([a,b])=>idx(q[a],q[b]))),odd=p=>p.reduce((s,v,i)=>s+p.slice(i+1).filter(w=>w<v).length,0)%2;
const Ps=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>P.filter(p=>p[i]===j&&odd(p))));
const arr=n=>Array.from({length:n},(_,i)=>i),find=(p,i)=>p[i]===i?i:p[i]=find(p,p[i]),join=(p,i,j)=>p[find(p,i)]=find(p,j);
function top(n,F){let p=arr(12*n),v=arr(4*n),c=arr(n);for(let [t,f,s,g,q] of F){join(c,t,s);for(let a=0;a<4;a++)if(a!==f)join(v,4*t+a,4*s+q[a]);E.forEach(([a,b],i)=>{if(a===f||b===f)return;let j=idx(q[a],q[b]),rev=+(q[a]>q[b]);for(let d=0;d<2;d++)join(p,12*t+2*i+d,12*s+2*j+(d^rev))})}
if(new Set(c.map((_,i)=>find(c,i))).size!==1)return;let map=new Map,deg=[],rows=[];for(let i=0;i<6*n;i++){let a=find(p,2*i),b=find(p,2*i+1);if(a===b)return;let k=Math.min(a,b);if(!map.has(k))map.set(k,map.size);let j=map.get(k);if(i%6===0)rows.push([]);rows.at(-1).push(j);deg[j]=(deg[j]||0)+1}
if(Math.min(...deg)!==6||deg.length<3||deg.length>5)return;
let vc=new Map;for(let i=0;i<4*n;i++){let a=find(v,i);if(!vc.has(a))vc.set(a,[0,new Set]);vc.get(a)[0]++;let t=i>>2,k=i%4;for(let j=0;j<6;j++)if(E[j].includes(k))vc.get(a)[1].add(find(p,12*t+2*j+Number(E[j][1]===k)))}
if([...vc.values()].some(([a,b])=>2*b.size>=a))return;let mx=0;for(let row of rows)for(let a=0;a<4;a++)mx=Math.max(mx,E.reduce((s,e,i)=>s+(e.includes(a)?528/deg[row[i]]:0),0));if(mx>=264)return;
return {rows,deg,links:[...vc.values()].map(([a,b])=>[a,b.size]),F,mx}}
const sideCache=new Map;function sideReach(b,d){let key=d+":"+b.join();if(sideCache.has(key))return sideCache.get(key);let Q=[b],S=new Set([b.join()]);for(let v of Q){let opts=[];for(let i=0;i<3;i++){let w=v.slice();w[i]+=i===2?1:-1;if(w[i]>=0&&w[i]<d)opts.push(w)}for(let i=0;i<2;i++)if(v[i]===v[2]&&v[i]>0){let w=v.slice();w[i]--;w[2]--;opts.push(w)}for(let w of opts){if(w[0]>w[1])[w[0],w[1]]=[w[1],w[0]];if(!S.has(w.join())){S.add(w.join());Q.push(w)}}}sideCache.set(key,S);return S}
const rc=new Map;function reach(v,d){let k=d+":"+v.join();if(rc.has(k))return rc.get(k);const G=Pedge.filter(q=>[0,3].includes(q[0])&&[0,3].includes(q[3]));let vis=new Set([v.join()]),Q=[v];for(let v of Q){let O=G.map(q=>q.map(i=>v[i]));if((v[1]-v[5])*(v[2]-v[4])<=0){for(let [i,j]of [[1,5],[2,4]]){let w=v.slice();[w[i],w[j]]=[w[j],w[i]];O.push(w)}}for(let i=0;i<6;i++){let w=v.slice();w[i]+=[0,3].includes(i)?1:-1;if(w[i]>=0&&w[i]<d)O.push(w)}for(let w of O)if(!vis.has(w.join())){vis.add(w.join());Q.push(w)}}rc.set(k,vis);return vis}
function models(W,dom,stopFirst=true,switchOn=false,cornerOn=false,sideReachOn=false,interleave=false){let rows=W.rows,n=rows.length,d=W.deg.length,orders=perms(arr(d)),count=0,witness=null,orderstats=[];for(let order of orders){let rank=arr(d);order.forEach((e,i)=>rank[e]=i);let vectors=rows.map(r=>r.map(e=>rank[e])),cand=[];for(let t=0;t<n;t++)for(let j=0;j<3;j++){let fr=Pedge.filter(q=>[j,j+3].includes(q[0])&&[j,j+3].includes(q[3])).map(q=>q.map(i=>vectors[t][i]));let safe=([r,a,b,o,c,d])=>{let q=(a,b,r,o)=>(Math.min(a,b)>=Math.min(r,o)&&Math.max(a,b)>=Math.max(r,o));return q(a,c,r,o)||q(b,d,r,o)||q(a,c,r,r)&&q(b,d,o,o)||q(a,c,o,o)&&q(b,d,r,r)};
cand.push({t,j,fr,ok:!fr.some(safe),es:[rows[t][j],rows[t][j+3]]})}
if(switchOn){const G=Pedge.filter(q=>[0,3].includes(q[0])&&[0,3].includes(q[3]));for(const A of cand){let vis=new Map(A.fr.map(v=>[v.join(),v])),queue=[...vis.values()];for(let v of queue){let opts=G.map(q=>q.map(i=>v[i]));if((v[1]-v[5])*(v[2]-v[4])<=0){for(let [i,j] of [[1,5],[2,4]]){let w=v.slice();[w[i],w[j]]=[w[j],w[i]];opts.push(w)}}for(let w of opts)if(!vis.has(w.join())){vis.set(w.join(),w);queue.push(w)}}A.from=queue}}if(interleave){for(const A of cand)A.reach=reach(A.fr[0],d)}let maskF=0,allowed=cand.map(x=>x.ok),force=cand.map(a=>cand.map((b,i)=>{if(!dom)return -1;return (a.reach?b.fr.some(w=>a.reach.has(w.join())):(a.from||a.fr).some(v=>b.fr.some(w=>[0,3].every(j=>w[j]>=v[j])&&[1,2,4,5].every(j=>w[j]<=v[j]))))?i:-1}).filter(i=>i>=0));
if(cornerOn){let cs=[];for(let t=0;t<n;t++){let ct=[];for(let v=0;v<4;v++){let cv=[];for(let f=0;f<4;f++){if(v===f){cv.push(null);continue}let [a,b]=[0,1,2,3].filter(i=>i!==v&&i!==f),p=[rank[rows[t][idx(v,a)]],rank[rows[t][idx(v,b)]]].sort((x,y)=>x-y),q=rank[rows[t][idx(a,b)]];cv.push([...p,q])}ct.push(cv)}cs.push(ct)}
const ge=(a,b)=>sideReachOn?sideReach(b,d).has(a.join()):a[0]<=b[0]&&a[1]<=b[1]&&a[2]>=b[2],corners=cand.map(({t,j})=>E[j].concat(E[j+3]).map(v=>{let e=[E[j],E[j+3]].find(q=>q.includes(v)),f=e.find(i=>i!==v);return [cs[t][v][f],...cs[t][v].filter((x,i)=>i!==v&&i!==f)]}));
for(let a=0;a<cand.length;a++)for(let b=0;b<cand.length;b++){if(force[a].includes(b))continue;if(corners[a].some(x=>corners[b].some(y=>ge(y[0],x[0])&&(ge(x[1],y[1])&&ge(x[2],y[2])||ge(x[1],y[2])&&ge(x[2],y[1])))))force[a].push(b)}}let c=0;function check(){let s=Array(n).fill(-1),pi=Array(d).fill(0);function rec(k){if(k===n){if(!s.some(v=>v>=0))return false;if(pi.every(z=>z===0||z===2))return false;for(let t=0;t<n;t++)if(s[t]===-1&&rows[t].some(e=>pi[e]===2))return false;for(let t=0;t<n;t++)if(s[t]>=0)for(let i of force[3*t+s[t]])if(s[i/3|0]!==i%3)return false;c++;witness={order,s:s.slice(),pi:pi.slice()};return stopFirst}
s[k]=-1;if(rec(k+1))return true;
for(let j=0;j<3;j++){let i=3*k+j;if(!allowed[i])continue;let [a,b]=cand[i].es;if(pi[a]===2||pi[b]===2||a===b&&pi[a]!==0)continue;pi[a]++;pi[b]++;s[k]=j;if(rec(k+1))return true;pi[a]--;pi[b]--}s[k]=-1;return false}return rec(0)}
if(check()&&stopFirst)return {count:1,witness};count+=c;orderstats.push(c)}return {count,witness,orderstats}}

const assert=(a,b)=>{if(!a)throw Error(b)};
const F=[[4,1,5,2,[0,2,1,3]],[3,3,5,3,[0,2,1,3]],[4,3,0,2,[0,1,3,2]],[1,0,2,1,[1,3,0,2]],[0,3,3,1,[3,2,0,1]],[1,2,4,2,[3,1,2,0]],[4,0,2,3,[3,1,2,0]],[1,3,5,0,[2,3,1,0]],[0,1,0,0,[3,0,1,2]],[3,2,1,1,[0,2,1,3]],[3,0,2,2,[2,0,3,1]],[5,1,2,0,[2,0,3,1]]];let faces=new Set,ends=Array(72).fill(0);
for(let [t,f,s,g,q]of F){assert(P.some(a=>a.join()===q.join())&&odd(q)&&q[f]===g,"valid face");for(let a of [4*t+f,4*s+g]){assert(!faces.has(a),"unique face");faces.add(a)}
for(let [T,X] of [[t,f],[s,g]])E.forEach(([u,v],i)=>{if(u!==X&&v!==X){ends[12*T+2*i]++;ends[12*T+2*i+1]++}})}
assert(faces.size===24&&ends.every(x=>x===2),"complete incidence");
let W=top(6,F);assert(W&&JSON.stringify(W.rows)===JSON.stringify([[0,1,2,2,1,2],[0,0,1,0,0,0],[0,0,0,0,0,1],[0,2,1,0,0,0],[0,2,1,0,0,1],[2,0,1,0,0,0]])&&W.deg.join()==="22,8,6"&&JSON.stringify(W.links)==="[[24,6]]"&&W.mx===242,"actual topology");
let old=models(W,true,false,true,true,false,true),now=models(W,true,false,true,true,true,true);
assert(old.count===3&&old.orderstats.join()==="0,0,1,1,0,1","previous full model");assert(now.count===0&&now.orderstats.every(x=>x===0),"new side closure");
const cases=[
 {order:[1,0,2],t:4,j:1,v:1,f:3,u:0,k:2,w:0,h:3,src:[[0,1,2],[0,1,1],[1,1,0]],dst:[[0,1,2],[0,2,2],[1,2,0]],perm:[1,2]},
 {order:[1,2,0],t:0,j:0,v:2,f:3,u:4,k:0,w:0,h:1,src:[[0,1,2],[1,1,0],[0,1,1]],dst:[[0,1,2],[0,2,2],[1,2,0]],perm:[2,1]},
 {order:[2,1,0],t:0,j:0,v:2,f:3,u:3,k:0,w:0,h:1,src:[[0,1,2],[0,0,1],[0,1,0]],dst:[[0,1,2],[1,2,2],[0,2,2]],perm:[2,1]}];
for(let C of cases){let rank=[0,0,0];C.order.forEach((e,i)=>rank[e]=i);
 let sig=(t,v,f)=>{let [a,b]=[0,1,2,3].filter(i=>i!==v&&i!==f),p=[rank[W.rows[t][idx(v,a)]],rank[W.rows[t][idx(v,b)]]].sort((x,y)=>x-y);return [...p,rank[W.rows[t][idx(a,b)]]]},cor=(t,v,f)=>[sig(t,v,f),...[0,1,2,3].filter(i=>i!==v&&i!==f).map(i=>sig(t,v,i))];
 assert(JSON.stringify(cor(C.t,C.v,C.f))===JSON.stringify(C.src)&&JSON.stringify(cor(C.u,C.w,C.h))===JSON.stringify(C.dst),"literal sides");
 assert([C.j,C.j+3].includes(idx(C.v,C.f))&&[C.k,C.k+3].includes(idx(C.w,C.h)),"literal packet corners");
 assert(sideReach(C.src[0],3).has(C.dst[0].join())&&sideReach(C.dst[C.perm[0]],3).has(C.src[1].join())&&sideReach(C.dst[C.perm[1]],3).has(C.src[2].join()),"side reach");
 let e=[W.rows[C.t][C.j],W.rows[C.t][C.j+3],W.rows[C.u][C.k],W.rows[C.u][C.k+3]];assert(e.some(x=>e.filter(y=>y===x).length>=3),"actual overcap");
}
let keys=W.rows.map(r=>Pedge.map(q=>q.map(i=>r[i]).join("")).sort()[0]);assert(keys.join()==="012212,000001,000001,000012,001021,000012","canonical classes");
for(let C of cases){let vals=C.order.reduce((a,e,i)=>(a[e]=[2n,3n,100n][i],a),[]),q=Pedge.find(q=>q[0]===C.j&&q[3]===C.j+3),[r,a,b,o,c,d]=q.map(i=>vals[W.rows[C.t][i]]),N=a*b+c*d+r*(a*c+b*d)-(r*r-1n)*o,D1=r*r+a*a+d*d+2n*r*a*d-1n,D2=r*r+b*b+c*c+2n*r*b*c-1n;assert(N<0n&&N*N>D1*D2,"possible local flat in unique shape")}
console.log("PASS",{rows:W.rows,deg:W.deg,chi:6-36+24,strict:[W.mx,264],keys,old,now,cases:cases.length});
