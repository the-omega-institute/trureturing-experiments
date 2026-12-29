const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b));
function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p]))}
const P=perms([0,1,2,3]),Pedge=P.map(q=>E.map(([a,b])=>idx(q[a],q[b]))),odd=p=>p.reduce((s,v,i)=>s+p.slice(i+1).filter(w=>w<v).length,0)%2;
const Ps=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>P.filter(p=>p[i]===j&&odd(p))));
const arr=n=>Array.from({length:n},(_,i)=>i),find=(p,i)=>p[i]===i?i:p[i]=find(p,p[i]),join=(p,i,j)=>p[find(p,i)]=find(p,j);
function top(n,F){let p=arr(12*n),v=arr(4*n),c=arr(n);for(let [t,f,s,g,q] of F){join(c,t,s);for(let a=0;a<4;a++)if(a!==f)join(v,4*t+a,4*s+q[a]);E.forEach(([a,b],i)=>{if(a===f||b===f)return;let j=idx(q[a],q[b]),rev=+(q[a]>q[b]);for(let d=0;d<2;d++)join(p,12*t+2*i+d,12*s+2*j+(d^rev))})}
if(new Set(c.map((_,i)=>find(c,i))).size!==1)return;let map=new Map,deg=[],rows=[];for(let i=0;i<6*n;i++){let a=find(p,2*i),b=find(p,2*i+1);if(a===b)return;let k=Math.min(a,b);if(!map.has(k))map.set(k,map.size);let j=map.get(k);if(i%6===0)rows.push([]);rows.at(-1).push(j);deg[j]=(deg[j]||0)+1}
if(Math.min(...deg)!==6||deg.length<3||deg.length>5)return;
let vc=new Map;for(let i=0;i<4*n;i++){let a=find(v,i);if(!vc.has(a))vc.set(a,[0,new Set]);vc.get(a)[0]++;let t=i>>2,k=i%4;for(let j=0;j<6;j++)if(E[j].includes(k))vc.get(a)[1].add(find(p,12*t+2*j+Number(E[j][1]===k)))}
if([...vc.values()].some(([a,b])=>2*b.size>=a))return;let mx=0;for(let row of rows)for(let a=0;a<4;a++)mx=Math.max(mx,E.reduce((s,e,i)=>s+(e.includes(a)?60/deg[row[i]]:0),0));if(mx>=30)return;
return {rows,deg,links:[...vc.values()].map(([a,b])=>[a,b.size]),F,mx}}
function models(W,dom,stopFirst=true,switchOn=false){let rows=W.rows,n=rows.length,d=W.deg.length,orders=perms(arr(d)),count=0,witness=null,orderstats=[];for(let order of orders){let rank=arr(d);order.forEach((e,i)=>rank[e]=i);let vectors=rows.map(r=>r.map(e=>rank[e])),cand=[];for(let t=0;t<n;t++)for(let j=0;j<3;j++){let fr=Pedge.filter(q=>[j,j+3].includes(q[0])&&[j,j+3].includes(q[3])).map(q=>q.map(i=>vectors[t][i]));let safe=([r,a,b,o,c,d])=>{let q=(a,b,r,o)=>(Math.min(a,b)>=Math.min(r,o)&&Math.max(a,b)>=Math.max(r,o));return q(a,c,r,o)||q(b,d,r,o)||q(a,c,r,r)&&q(b,d,o,o)||q(a,c,o,o)&&q(b,d,r,r)};
cand.push({t,j,fr,ok:!fr.some(safe),es:[rows[t][j],rows[t][j+3]]})}
if(switchOn){const G=Pedge.filter(q=>[0,3].includes(q[0])&&[0,3].includes(q[3]));for(const A of cand){let vis=new Map(A.fr.map(v=>[v.join(),v])),queue=[...vis.values()];for(let v of queue){let opts=G.map(q=>q.map(i=>v[i]));if((v[1]-v[5])*(v[2]-v[4])<=0){for(let [i,j] of [[1,5],[2,4]]){let w=v.slice();[w[i],w[j]]=[w[j],w[i]];opts.push(w)}}for(let w of opts)if(!vis.has(w.join())){vis.set(w.join(),w);queue.push(w)}}A.from=queue}}let maskF=0,allowed=cand.map(x=>x.ok),force=cand.map(a=>cand.map((b,i)=>{if(!dom)return -1;return (a.from||a.fr).some(v=>b.fr.some(w=>[0,3].every(j=>w[j]>=v[j])&&[1,2,4,5].every(j=>w[j]<=v[j])))?i:-1}).filter(i=>i>=0));
let c=0;function check(){let s=Array(n).fill(-1),pi=Array(d).fill(0);function rec(k){if(k===n){if(!s.some(v=>v>=0))return false;if(pi.every(z=>z===0||z===2))return false;for(let t=0;t<n;t++)if(s[t]===-1&&rows[t].some(e=>pi[e]===2))return false;for(let t=0;t<n;t++)if(s[t]>=0)for(let i of force[3*t+s[t]])if(s[i/3|0]!==i%3)return false;c++;witness={order,s:s.slice(),pi:pi.slice()};return stopFirst}
s[k]=-1;if(rec(k+1))return true;
for(let j=0;j<3;j++){let i=3*k+j;if(!allowed[i])continue;let [a,b]=cand[i].es;if(pi[a]===2||pi[b]===2||a===b&&pi[a]!==0)continue;pi[a]++;pi[b]++;s[k]=j;if(rec(k+1))return true;pi[a]--;pi[b]--}s[k]=-1;return false}return rec(0)}
if(check()&&stopFirst)return {count:1,witness};count+=c;orderstats.push(c)}return {count,witness,orderstats}}

const assert=(a,b)=>{if(!a)throw Error(b)};
const F=[[3,0,2,1,[1,2,3,0]],[1,1,0,1,[0,1,3,2]],[0,3,5,0,[1,2,3,0]],[0,2,4,2,[0,3,2,1]],[4,1,1,0,[3,0,1,2]],[1,3,2,3,[2,1,0,3]],[5,2,5,3,[2,0,3,1]],[0,0,4,3,[3,2,0,1]],[2,2,3,2,[1,0,2,3]],[4,0,3,3,[3,1,2,0]],[2,0,5,1,[1,3,0,2]],[1,2,3,1,[2,3,1,0]]];
let faces=new Set,ends=Array(72).fill(0);for(let [t,f,s,g,q] of F){assert(P.some(a=>a.join()===q.join())&&odd(q)&&q[f]===g,"valid face");for(let a of [4*t+f,4*s+g]){assert(!faces.has(a),"unique face");faces.add(a)}
for(let [T,X] of [[t,f],[s,g]])E.forEach(([u,v],i)=>{if(u!==X&&v!==X){ends[12*T+2*i]++;ends[12*T+2*i+1]++}})}
assert(faces.size===24&&ends.every(x=>x===2),"complete incidences");
let W=top(6,F);assert(W&&JSON.stringify(W.rows)===JSON.stringify([[0,1,0,0,1,2],[0,0,1,0,2,1],[1,0,0,1,2,0],[1,1,2,0,0,1],[0,2,0,1,1,1],[1,1,0,2,1,0]])&&W.deg.join()==="15,15,6"&&JSON.stringify(W.links)==="[[24,6]]"&&W.mx===18,"actual topology/degree/strict corner");
let old=models(W,true,false),sw=models(W,true,false,true);
assert(old.count===1&&old.orderstats.join()==="1,0,0,0,0,0"&&old.witness.s.join()==="-1,-1,-1,-1,-1,0","old dominance unique survivor");
assert(sw.count===0&&sw.orderstats.every(x=>x===0),"new switch closure");
const src=[2,1,0,1,1,0],dst=[2,0,0,1,1,1],hasFrame=(t,j,v)=>Pedge.some(q=>[j,j+3].includes(q[0])&&[j,j+3].includes(q[3])&&q.map(i=>W.rows[t][i]).join()===v.join());
assert(hasFrame(5,0,src)&&hasFrame(3,2,dst)&&hasFrame(4,1,dst),"literal three-packet switch");
let q=src.slice();[q[1],q[5]]=[q[5],q[1]];assert(q.join()===dst.join()&&(src[1]-src[5])*(src[2]-src[4])<0,"single strict switch");
assert([[5,0],[3,2],[4,1]].every(([t,j])=>[W.rows[t][j],W.rows[t][j+3]].sort().join()==="1,2"),"three active copies exceed fullturn");
console.log("PASS",{rows:W.rows,deg:W.deg,link:W.links,strict:[W.mx,30],old,sw,src,dst});
