"use strict";
const rng=n=>Array.from({length:n},(_,i)=>i);
function product(lists){let out=[[]];for(let xs of lists)out=out.flatMap(a=>xs.map(x=>[...a,x]));return out;}
const dist=(a,b)=>a.reduce((s,v,i)=>s+Number(v!==b[i]),0);
function parts(n){let out=[];function rec(a,k){if(a.length===n){out.push(a);return;}for(let j=0;j<=k;j++)rec([...a,j],Math.max(k,j+1));}rec([],0);return out;}
function matrix(dims,S,pt){let adj=pt.map((a,i)=>pt.flatMap((b,j)=>S[i]&&S[j]&&dist(a,b)===1?[j]:[]));return adj;}
function iso(S,pt,adj){for(let i=0;i<pt.length;i++)if(S[i]){let D=pt.map(()=>Infinity),Q=[i];D[i]=0;for(let j=0;j<Q.length;j++)for(let k of adj[Q[j]])if(!isFinite(D[k])){D[k]=D[Q[j]]+1;Q.push(k);}for(let j=0;j<pt.length;j++)if(S[j]&&D[j]!==dist(pt[i],pt[j]))return false;}return true;}
function allBoxes(dims){return product(dims.map(n=>rng((1<<n)-1).map(x=>x+1)));}
function connected(A,adj){if(!A.length)return true;const set=new Set(A),Q=[A[0]],seen=new Set(Q);for(let j=0;j<Q.length;j++)for(let k of adj[Q[j]])if(set.has(k)&&!seen.has(k)){seen.add(k);Q.push(k);}return Q.length===A.length;}
function chromatic(G){if(!G.length)return 0;let best=G.length;for(let p of parts(G.length)){const k=new Set(p).size;if(k>=best)continue;if(G.every((r,i)=>r.every((e,j)=>!e||p[i]!==p[j])))best=k;}return best;}
let seed=2917;const random=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/2**32*n);};
let supports=0,isometric=0,boxchecks=0,descentChecks=0,labelPartitions=0,witnesses=0,ferrers=0,ferrersLabels=0,robustChecks=0;
for(let dims of [[1],[2,2],[2,3],[3,3],[2,2,2],[1,2,2,2],[2,2,3]]){
 const pt=product(dims.map(rng)),N=pt.length,boxes=allBoxes(dims),Ps=product(dims.map(parts));
 for(let bits=0;bits<2**N;bits++){
  const S=pt.map((p,i)=>Boolean(bits>>i&1));const observed=rng(N).filter(i=>S[i]);supports++;
  const A=matrix(dims,S,pt),is=iso(S,pt,A);if(is)isometric++;
  let bad=boxes.find(B=>{boxchecks++;return !connected(observed.filter(j=>pt[j].every((v,i)=>B[i]>>v&1)),A);});
  if(Boolean(bad)===is)throw Error("box equivalence");
  let D=true,badPair;
  for(let i of observed)for(let j of observed){descentChecks++;if(i!==j&&!A[i].some(k=>dist(pt[k],pt[j])===dist(pt[i],pt[j])-1)){D=false;badPair=[i,j];}}
  if(D!==is)throw Error("descent equivalence");
  if(!is){
   let [i,j]=badPair, x=pt[i],y=pt[j],code=z=>z.map((v,k)=>Number(v!==x[k]&&v!==y[k])).join("");
   if(code(x)!==code(y)||A[i].some(k=>code(pt[k])===code(x)))throw Error("binary obstruction");witnesses++;
  }
  if(dims.length===2){
   const nested=rng(dims[0]).every(a=>rng(dims[0]).every(b=>{
    const aa=rng(dims[1]).filter(j=>S[pt.findIndex(p=>p[0]===a&&p[1]===j)]),bb=rng(dims[1]).filter(j=>S[pt.findIndex(p=>p[0]===b&&p[1]===j)]);
    return aa.every(v=>bb.includes(v))||bb.every(v=>aa.includes(v));
   }));
   if(nested!==is)throw Error("Ferrers geometry");ferrers++;
  }
  if(is){
    for(let trial=0;trial<3;trial++){
      const P=trial===0?dims.map(n=>rng(n).map(()=>0)):Ps[random(Ps.length)];
      const labels=pt.map(()=>random(41)-20),eps=dims.map(()=>0);
      const code=j=>pt[j].map((v,i)=>P[i][v]).join(",");
      for(const j of observed)for(const k of A[j])if(code(j)===code(k)){
        const i=pt[j].findIndex((v,i)=>v!==pt[k][i]);
        eps[i]=Math.max(eps[i],Math.abs(labels[j]-labels[k]));
      }
      for(const j of observed)for(const k of observed)if(code(j)===code(k)){
        const budget=pt[j].reduce((s,v,i)=>s+(v===pt[k][i]?0:eps[i]),0);
        if(Math.abs(labels[j]-labels[k])>budget)throw Error("weighted stability");
        robustChecks++;
      }
    }
  }
  if(!is||N>9)continue;
  for(let f=0;f<2**observed.length;f++){
   const labels=pt.map(()=>0);observed.forEach((j,k)=>labels[j]=f>>k&1);
   const G=dims.map((n,i)=>rng(n).map(()=>rng(n).map(()=>false)));
   for(let j of observed)for(let k of A[j])if(labels[j]!==labels[k]){
    const a=pt[j],b=pt[k],i=a.findIndex((v,i)=>v!==b[i]);G[i][a[i]][b[i]]=true;
   }
   if(dims.length===2){
    for(let i=0;i<2;i++){
     const types=rng(dims[i]).map(v=>rng(dims[1-i]).map(w=>{const j=pt.findIndex(p=>p[i]===v&&p[1-i]===w);return S[j]?labels[j]:-1;}));
     const uniq=[...new Map(types.map(x=>[x.join(","),x])).values()];
     const extendsTo=(a,b)=>a.every((v,j)=>v===-1||v===b[j]);
     const max=uniq.filter(a=>!uniq.some(b=>a!==b&&extendsTo(a,b))).length;
     if(max!==chromatic(G[i]))throw Error("maximal type formula");ferrersLabels++;
    }
   }
   for(let P of Ps){
    const local=G.every((g,i)=>g.every((r,a)=>r.every((e,b)=>!e||P[i][a]!==P[i][b])));
    const code=j=>pt[j].map((v,i)=>P[i][v]).join(",");
    let C=new Map(),global=true;for(let j of observed){let c=code(j);if(C.has(c)&&C.get(c)!==labels[j])global=false;C.set(c,labels[j]);}
    if(local!==global)throw Error("label factor mismatch");labelPartitions++;
   }
  }
 }
}
let graphs=0, graphPairs=0,graphColor=0, largedim=0;
const pop=x=>rng(32).reduce((s,i)=>s+(x>>i&1),0);
for(let n=1;n<=5;n++){
 const all=rng(n).flatMap(i=>rng(n).flatMap(j=>i<j?[[i,j]]:[]));
 for(let mask=0;mask<2**all.length;mask++){
  const edges=all.filter((e,i)=>mask>>i&1),m=edges.length;let d=2;while(rng(1<<d).filter(v=>pop(v)===Math.floor(d/2)).length<m)d++;
  if(d>largedim)largedim=d;
  const tags=rng(1<<d).filter(v=>pop(v)===Math.floor(d/2)).slice(0,m);
  const rows=rng(n).map(v=>new Map([[0,0]]));
  edges.forEach(([a,b],i)=>{const t=tags[i];for(let s=0;s<1<<d;s++)if((s&t)===s){rows[a].set(s,0);rows[b].set(s,s===t?1:0);}});
  const G=rng(n).map(()=>rng(n).map(()=>false));edges.forEach(([a,b])=>G[a][b]=G[b][a]=true);
  const G2=rng(n).map(a=>rng(n).map(b=>[...rows[a]].some(([s,l])=>rows[b].has(s)&&rows[b].get(s)!==l)));
  if(JSON.stringify(G)!==JSON.stringify(G2))throw Error("graph realization");
  const pts=rows.flatMap((r,v)=>[...r.keys()].map(s=>[v,s]));
  for(const [a,s] of pts)for(const [b,t] of pts){let u=s&t;if(!rows[a].has(u)||!rows[b].has(u))throw Error("meet geodesic");graphPairs++;}
  for(const p of parts(n)){let a=G.every((r,i)=>r.every((e,j)=>!e||p[i]!==p[j]));let C=new Map(),ok=true;for(let [v,s] of pts){let k=p[v]+","+s,l=rows[v].get(s);if(C.has(k)&&C.get(k)!==l)ok=false;C.set(k,l);}if(a!==ok)throw Error("color realization");graphColor++;}
  graphs++;
 }
}
console.log({supports,isometric,boxchecks,descentChecks,labelPartitions,witnesses,ferrers,ferrersLabels,graphs,graphPairs,graphColor,largedim,robustChecks});