"use strict";
const range=n=>Array.from({length:n},(_,i)=>i);
function prod(lists){let p=[[]];for(const a of lists)p=p.flatMap(x=>a.map(y=>[...x,y]));return p;}
function parts(n){let p=[];function rec(a,k){if(a.length===n){p.push(a);return;}for(let j=0;j<=k;j++)rec([...a,j],Math.max(k,j+1));}rec([],0);return p;}
const dist=(x,y)=>x.reduce((s,v,i)=>s+Number(v!==y[i]),0);
const between=(x,z,y)=>x.every((v,i)=>z[i]===v||z[i]===y[i]);
const essential=(T,x,y)=>x!==y&&!T.some((z,k)=>k!==x&&k!==y&&between(T[x],z,T[y]));
function cmpEdges(n){return range(n).flatMap(i=>range(n).flatMap(j=>i<j?[[i,j]]:[]));}
function connected(A,E){if(A.length<2)return true;let set=new Set(A),q=[A[0]],seen=new Set(q);for(let i=0;i<q.length;i++)for(const [a,b] of E){let z=a===q[i]?b:b===q[i]?a:-1;if(set.has(z)&&!seen.has(z)){seen.add(z);q.push(z);}}return q.length===A.length;}
function fibers(S,P){const m=new Map();S.forEach((x,j)=>{let c=x.map((v,i)=>P[i][v]).join(",");if(!m.has(c))m.set(c,[]);m.get(c).push(j);});return [...m.values()];}
function criterion(S,J,E){
 const m=new Map();S.forEach((x,i)=>{const k=J.map(j=>x[j]).join(",");if(!m.has(k))m.set(k,{pt:J.map(j=>x[j]),A:[]});m.get(k).A.push(i);});
 const atoms=[...m.values()],T=atoms.map(v=>v.pt),idx=new Map();atoms.forEach((a,i)=>a.A.forEach(v=>idx.set(v,i)));
 const cross=new Set(E.flatMap(([a,b])=>idx.get(a)!==idx.get(b)?[Math.min(idx.get(a),idx.get(b))+","+Math.max(idx.get(a),idx.get(b))]:[]));
 return atoms.every(a=>connected(a.A,E))&&cmpEdges(T.length).every(([a,b])=>!essential(T,a,b)||cross.has(a+","+b));
}
function allParts(dims,J){return prod(dims.map((n,i)=>J.includes(i)?parts(n):[range(n).map(()=>0)]));}
function direct(S,Ps,E){return Ps.every(P=>fibers(S,P).every(A=>connected(A,E)));}
const finiteDist=(A,E,W)=>{
 if(A.length<2)return {diam:0,D:A.map(()=>[0])};
 const D=A.map((a,i)=>A.map((b,j)=>i===j?0:Infinity)),idx=new Map(A.map((a,i)=>[a,i]));
 for(let k=0;k<E.length;k++){let [a,b]=E[k];if(!idx.has(a)||!idx.has(b))continue;let i=idx.get(a),j=idx.get(b);D[i][j]=Math.min(D[i][j],W[k][0]);D[j][i]=Math.min(D[j][i],W[k][1]);}
 for(let k=0;k<A.length;k++)for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)D[i][j]=Math.min(D[i][j],D[i][k]+D[k][j]);
 return {diam:Math.max(...D.flat()),D};
};
let seed=292911;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/2**32*n);};
let supports=0,fullEssential=0,missingWitness=0,projectionChecks=0,robustChecks=0,potentialChecks=0,mstPanels=0,mstGraphs=0,signedChecks=0;
for(const dims of [[1],[2,2],[2,3],[2,2,2],[3,3],[2,2,3]]){
 const U=prod(dims.map(range)),allJ=range(1<<dims.length).map(m=>range(dims.length).filter(i=>m>>i&1));
 for(let m=0;m<1<<U.length;m++){
  const S=U.filter((x,i)=>m>>i&1),all=cmpEdges(S.length),E=all.filter(([a,b])=>essential(S,a,b)),Ps=allParts(dims,range(dims.length));supports++;
  if(!direct(S,Ps,E))throw Error("full essential suff");fullEssential++;
  for(const [a,b] of E){
   let box=range(S.length).filter(i=>between(S[a],S[i],S[b]));
   if(box.length!==2||connected(box,E.filter(e=>e[0]!==a||e[1]!==b)))throw Error("missing witness");missingWitness++;
  }
  for(const J of allJ){
   const PN=allParts(dims,J);
   for(let trial=0;trial<2;trial++){
    const G=trial===0?all.filter(()=>rnd(2)):E;
    if(direct(S,PN,G)!==criterion(S,J,G))throw Error("project criterion");projectionChecks++;
    if(trial===1&&S.length>0&&S.length<=8&&rnd(4)===0){
     const W=G.map(()=>{let w=rnd(8);return [w,w];});
     let truth=Math.max(0,...PN.flatMap(P=>fibers(S,P).map(A=>finiteDist(A,G,W).diam)));
     let cyl=0;
     for(let a=0;a<S.length;a++)for(let b=0;b<S.length;b++){
      let A=range(S.length).filter(z=>J.every(i=>S[z][i]===S[a][i]||S[z][i]===S[b][i]));
      const D=finiteDist(A,G,W).D;
      cyl=Math.max(cyl,D[A.indexOf(a)][A.indexOf(b)]);
      if(Number.isFinite(D[A.indexOf(a)][A.indexOf(b)])){
       const v=D[A.indexOf(a)];for(let e=0;e<G.length;e++){let [i,j]=G[e],ii=A.indexOf(i),jj=A.indexOf(j);if(ii>=0&&jj>=0&&Number.isFinite(v[ii])&&Number.isFinite(v[jj])){if(Math.abs(v[ii]-v[jj])>W[e][0])throw Error("potential");potentialChecks++;}}
      }
     }
     if(truth!==cyl)throw Error("uniform robust");robustChecks++;
    }
   }
  }
 }
}
// Independent brute acquisition cost comparison over all graph subsets.
for(let trial=0;trial<300;trial++){
 const dims=[3,2],U=prod(dims.map(range)),S=U.filter(()=>rnd(3)!==0).slice(0,5),J=range(2).filter(()=>rnd(2)),all=cmpEdges(S.length),W=all.map(()=>rnd(12)),Ps=allParts(dims,J);
 let brute=Infinity;for(let m=0;m<1<<all.length;m++){const E=all.filter((_,i)=>m>>i&1);if(direct(S,Ps,E))brute=Math.min(brute,W.reduce((s,v,i)=>s+(m>>i&1?v:0),0));mstGraphs++;}
 const m=new Map();S.forEach((x,i)=>{const k=J.map(j=>x[j]).join(",");if(!m.has(k))m.set(k,{pt:J.map(j=>x[j]),A:[]});m.get(k).A.push(i);});
 const atoms=[...m.values()],T=atoms.map(a=>a.pt),edgeCost=(a,b)=>W[all.findIndex(e=>e[0]===Math.min(a,b)&&e[1]===Math.max(a,b))];let cost=0;
 for(const {A} of atoms){let seen=new Set(A.slice(0,1));while(seen.size<A.length){let opts=A.flatMap(a=>seen.has(a)?A.flatMap(b=>!seen.has(b)?[[edgeCost(a,b),b]]:[]):[]).sort((x,y)=>x[0]-y[0]);cost+=opts[0][0];seen.add(opts[0][1]);}}
 for(const [a,b] of cmpEdges(T.length))if(essential(T,a,b))cost+=Math.min(...atoms[a].A.flatMap(i=>atoms[b].A.map(j=>edgeCost(i,j))));
 if(cost!==brute)throw Error("MST cost");mstPanels++;
}
// Directed interval bounds from explicit feasible label and arbitrary integer signed tolerances.
for(let z=0;z<1000;z++){
 let n=1+rnd(8),f=range(n).map(()=>rnd(41)-20),A=range(n),E=cmpEdges(n).filter(()=>rnd(4)!==0),W=E.map(([i,j])=>[f[j]-f[i]+rnd(5),f[i]-f[j]+rnd(5)]);
 let {D}=finiteDist(A,E,W);
 for(let i=0;i<n;i++){if(D[i][i]!==0)throw Error("negative cycle");for(let j=0;j<n;j++){if(f[j]-f[i]>D[i][j])throw Error("feasible bounds");if(!Number.isFinite(D[i][j]))continue;let p=D[i];for(let k=0;k<E.length;k++){let [u,v]=E[k];if(Number.isFinite(p[u])&&Number.isFinite(p[v])){if(p[v]-p[u]>W[k][0]||p[u]-p[v]>W[k][1])throw Error("directed potential");signedChecks++;}}}}
}
console.log({supports,fullEssential,missingWitness,projectionChecks,robustChecks,potentialChecks,mstPanels,mstGraphs,signedChecks});
let medianSupports=0,medianPairs=0,medianTriples=0,compressed=0;
for(let n=1;n<=4;n++){
 const N=1<<n;
 for(let bits=0;bits<1<<N;bits++){
  const S=range(N).filter(i=>bits>>i&1);
  let closed=true;
  outer:for(const x of S)for(const y of S)for(const z of S){let m=(x&y)|(x&z)|(y&z);if(!(bits>>m&1)){closed=false;break outer;}}
  if(!closed)continue;medianSupports++;
  if(!S.length)continue;
  const K=new Map();
  for(let i=0;i<n;i++){let sig=S.map(x=>x>>i&1).join("");if(sig.split("").every(c=>c===sig[0]))continue;let inv=[...sig].map(c=>c==="0"?"1":"0").join(""),key=sig<inv?sig:inv;if(!K.has(key))K.set(key,i);}
  const J=[...K.values()];compressed+=J.length;
  let T=S.map(x=>J.map(i=>x>>i&1));if(new Set(T.map(v=>v.join(""))).size!==S.length)throw Error("compression not injective");
  const E=cmpEdges(S.length).filter(([a,b])=>!S.some((z,k)=>k!==a&&k!==b&&((z^S[a])&~(S[a]^S[b]))===0));
  for(const [a,b] of cmpEdges(S.length)){if((dist(T[a],T[b])===1)!==E.some(e=>e[0]===a&&e[1]===b))throw Error("median essential class");medianPairs++;}
  let {D}=finiteDist(range(S.length),E,E.map(()=>[1,1]));
  for(let a=0;a<S.length;a++)for(let b=0;b<S.length;b++)for(let c=0;c<S.length;c++){
   let m=(S[a]&S[b])|(S[a]&S[c])|(S[b]&S[c]),u=S.indexOf(m);
   if(u<0||D[a][u]+D[u][b]!==D[a][b]||D[a][u]+D[u][c]!==D[a][c]||D[b][u]+D[u][c]!==D[b][c])throw Error("median path");
   if(S.filter((_,v)=>D[a][v]+D[v][b]===D[a][b]&&D[a][v]+D[v][c]===D[a][c]&&D[b][v]+D[v][c]===D[b][c]).length!==1)throw Error("median unique");
   medianTriples++;
  }
 }
}
console.log({medianSupports,medianPairs,medianTriples,compressed});
