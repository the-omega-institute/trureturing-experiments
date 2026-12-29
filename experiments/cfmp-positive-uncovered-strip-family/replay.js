function run(m){
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]];
function assert(x){if(!x)throw Error("control")}
const initial=[];for(let s=0;s<m;s++)initial.push([[s,0],[s+1,0],[s+1,1]],[[s,0],[s+1,1],[s,1]]);
const eq=(a,b)=>a.every((x,i)=>x===b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]),deck=d=>d[0]%m===0;
function key(P){let ks=[];for(let p of P){let d=[p[0]-(p[0]%m+m)%m,p[1]];ks.push(P.map(x=>sub(x,d).join(",")).sort().join(";"))}return ks.sort()[0]}
let em=new Map();for(let P of initial)for(let j=0;j<3;j++){let a=P[j],b=P[(j+1)%3],c=P[(j+2)%3],k=key([a,b]);if(!em.has(k))em.set(k,[]);em.get(k).push([a,b,c])}
assert(em.size===3*m&&[...em.values()].every(x=>x.length===2));
const cells=[],pairs=[],first=new Map(),last=new Map();
function face(t,f){return cells[t].map((p,i)=>({p,i})).filter(x=>x.i!==f)}
function match(t,f,s,g){let A=face(t,f),B=face(s,g);for(let b of B){let d=sub(b.p,A[0].p);if(!deck(d))continue;let p=Array(4).fill(-1);p[f]=g;for(let a of A){let x=B.find(c=>eq(c.p,add(a.p,d)));if(x)p[a.i]=x.i}if(p.every(x=>x>=0))return p}return null}
function join(t,f,s,g){let p=match(t,f,s,g);assert(p);pairs.push([t,f,s,g,p])}
for(let [[a,b,c],[a2,b2,d2]] of em.values()){
 let d=null;for(let [p,q] of [[a2,b2],[b2,a2]]){let v=sub(a,p);if(deck(v)&&eq(add(q,v),b))d=add(d2,v)}assert(d&&!eq(c,d));let t=cells.length;cells.push([a,b,c,d],[c,d,a,b]);
 for(let f of [2,3]){let k=key(face(t,f).map(x=>x.p));if(last.has(k)){let [s,g]=last.get(k);join(s,g,t,f)}else first.set(k,[t,f])}
 for(let f of [0,1]){let cand=[2,3].filter(g=>match(t,f,t+1,g));assert(cand.length===1);join(t,f,t+1,cand[0])}
 for(let f of [0,1])last.set(key(face(t+1,f).map(x=>x.p)),[t+1,f])
}
let branches=new Set(),AK=new Set(initial.filter((_,i)=>i%2===0).map(key));for(let [k,[t,f]] of first){let [s,g]=last.get(k);if(AK.has(k))branches.add(pairs.length);join(s,g,t,f)}
assert(cells.length===6*m&&pairs.length===12*m&&first.size===2*m&&branches.size===m);
function dsu(n){let p=Array.from({length:n},(_,i)=>i);let get=i=>p[i]===i?i:(p[i]=get(p[i]));return {get,join:(i,j)=>p[get(i)]=get(j)}}
let orient=Array(6*m).fill(0);orient[0]=1;function parity(p){let z=p.reduce((n,a,i)=>n+p.slice(i+1).filter(b=>b<a).length,0);return (-1)**z}
for(let k=0;k<6*m;k++)for(let [t,f,s,g,p] of pairs){let z=-parity(p);if(orient[t]){if(orient[s])assert(orient[s]===z*orient[t]);else orient[s]=z*orient[t]}else if(orient[s])orient[t]=z*orient[s]}assert(orient.every(x=>x));
function lift(sheets,branch){let n=6*m*sheets,S=dsu(6*n),C=dsu(4*n),O=dsu(12*n),adj=dsu(n),checks=0;for(let [i,P] of pairs.entries()){let [t,f,s,g,p]=P;for(let h=0;h<sheets;h++){let a=t*sheets+h,b=s*sheets+(branch.has(i)?1-h:h);adj.join(a,b);for(let j=0;j<4;j++)if(j!==f)C.join(4*a+j,4*b+p[j]);for(let j=0;j<6;j++){let [u,v]=E[j];if(u===f||v===f)continue;let u1=p[u],v1=p[v],k=E.findIndex(([x,y])=>(x===u1&&y===v1)||(x===v1&&y===u1));assert(k>=0);S.join(6*a+j,6*b+k);let flip=E[k][0]!==u1?1:0;O.join(12*a+2*j,12*b+2*k+flip);O.join(12*a+2*j+1,12*b+2*k+1-flip);checks++}}}
assert(new Set(Array.from({length:n},(_,i)=>adj.get(i))).size===1);
let Lmap=new Map(),L=Array.from({length:n},(_,t)=>Array.from({length:6},(_,j)=>{let r=S.get(6*t+j);if(!Lmap.has(r))Lmap.set(r,Lmap.size);return Lmap.get(r)})),x=Array(Lmap.size).fill(0n),deg=Array(Lmap.size).fill(0),pi=Array(Lmap.size).fill(0);
for(let t=0;t<n;t++)for(let j=0;j<6;j++){let e=L[t][j],bt=Math.floor(t/sheets);deg[e]++;if(j===0||j===3)pi[e]++;let v=(bt%2===0?j===3:j===0)?17n:2n;assert(x[e]===0n||x[e]===v);x[e]=v;assert(O.get(12*t+2*j)!==O.get(12*t+2*j+1))}
let lm=new Map();for(let t=0;t<n;t++)for(let j=0;j<4;j++){let v=C.get(4*t+j);if(!lm.has(v))lm.set(v,{F:0,vs:new Set()});let z=lm.get(v);z.F++;for(let k=0;k<6;k++)if(E[k].includes(j)){let k1=E[k][0]===j?0:1;z.vs.add(O.get(12*t+2*k+k1))}}
let links=[...lm.values()].map(({F,vs})=>[vs.size,3*F/2,F]);return {L,x,deg,pi,links,checks}}
let base=lift(1,new Set());assert(base.x.length===6*m&&base.pi.every(x=>x===2));assert(base.deg.every((d,i)=>d===(base.x[i]===2n?10:2)));assert(base.links.length===m&&base.links.every(([v,e,f])=>v===12&&e===36&&f===24));
let doubled=lift(2,branches);assert(doubled.x.length===9*m&&doubled.pi.filter(x=>x===4).length===3*m);assert(doubled.deg.every((d,i)=>d===(doubled.x[i]===2n?20:2)));assert(doubled.links.length===m&&doubled.links.every(([v,e,f])=>v===18&&e===72&&f===48));
function det(A){if(!A.length)return 1n;return A[0].reduce((z,v,j)=>z+(j%2?-1n:1n)*v*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n)}
function normals(L,x){let A=[],O=new Set(),counts=[],defects=[];for(let R of L){let G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1n:0n));E.forEach(([i,j],k)=>G[i][j]=G[j][i]=-x[R[k]]);let D=-det(G);assert(D>=0n);defects.push(D.toString());if(D>0n){R.forEach(e=>O.add(e));continue}let a=Array(x.length).fill(0n);E.forEach(([i,j],k)=>a[R[k]]+=2n*((i+j)%2?-1n:1n)*det(G.filter((_,r)=>r!==i).map(r=>r.filter((_,c)=>c!==j))));let k=A.findIndex(b=>a.join()===b.join());if(k<0){A.push(a);counts.push(1)}else counts[k]++}return {A,O,counts,defects}}
let full=normals(doubled.L,doubled.x);assert(full.A.length===6*m&&full.counts.every(c=>c===2));let high=doubled.x.map((x,i)=>x===17n?i:-1).filter(i=>i>=0);assert(high.length===6*m);for(let a of full.A)assert(high.filter(i=>a[i]!==0n).length===1);for(let i of high)assert(full.A.filter(a=>a[i]!==0n).length===1);
let order=[2,3,0,1];for(let t=0;t<6*m;t+=2)for(let h=0;h<2;h++)for(let [j,[a,b]] of E.entries()){let k=E.findIndex(([c,d])=>(c===order[a]&&d===order[b])||(c===order[b]&&d===order[a]));assert(k>=0&&doubled.L[2*t+h][j]===doubled.L[2*(t+1)+h][k])}
let y=doubled.x.slice();y[high[0]]=2n;let part=normals(doubled.L,y);assert(part.A.length===6*m-1&&part.O.size===5&&part.defects.filter(x=>x==="135").length===2);let U=Array.from({length:y.length},(_,i)=>i).filter(i=>!part.O.has(i));for(let a of part.A)assert(high.filter(i=>U.includes(i)&&a[i]!==0n).length===1);
let positive=Array(y.length).fill(0);for(let [t,R] of doubled.L.entries()){if(part.defects[t]!=="0")R.forEach(e=>positive[e]++);else{positive[R[0]]++;positive[R[3]]++}}assert(positive.every(x=>x>0));
return {m,baseCells:base.L.length,baseOwners:base.x.length,baseLinks:base.links.length,branchFaces:branches.size,doubledCells:doubled.L.length,doubledOwners:doubled.x.length,links:doubled.links.length,linkTuple:doubled.links[0],fullRank:full.A.length,fullW:doubled.x.length-full.A.length,partialCovered:part.O.size,partialRank:part.A.length,partialW:U.length-part.A.length,partialConeDim:part.O.size+part.A.length,positive:positive.length,faceChecks:base.checks+doubled.checks}
}
console.log(JSON.stringify([2,3,4,5,6,8,10].map(run)));
