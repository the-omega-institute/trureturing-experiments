const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]];
const P=[[0,1],[1,0],[0,1],[0,1]];
function assert(b){if(!b)throw Error("control")}
function dsu(n){let p=Array.from({length:n},(_,i)=>i);let get=i=>p[i]===i?i:(p[i]=get(p[i]));return {get,join:(i,j)=>p[get(i)]=get(j)}}
let S=dsu(24),V=dsu(16),F=0;for(let t=0;t<2;t++)for(let f=0;f<4;f++){let u=2+P[f][t];for(let j=0;j<6;j++)if(!E[j].includes(f)){S.join(6*t+j,6*u+j);F++}for(let j=0;j<4;j++)if(j!==f)V.join(4*t+j,4*u+j)}
let roots=new Map(),lab=Array.from({length:4},(_,t)=>Array.from({length:6},(_,j)=>{let r=S.get(6*t+j);if(!roots.has(r))roots.set(r,roots.size);return roots.get(r)}));let vr=new Map(),vert=Array.from({length:4},(_,t)=>Array.from({length:4},(_,j)=>{let r=V.get(4*t+j);if(!vr.has(r))vr.set(r,vr.size);return vr.get(r)}));assert(roots.size===9);assert(F===24);
function det(A){if(!A.length)return 1n;return A[0].reduce((z,v,j)=>z+(j%2?-1n:1n)*v*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n)}
function gram(R,x){let G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?2n:0n));E.forEach(([u,v],k)=>G[u][v]=G[v][u]=-x[R[k]]);return G}
let x=Array(9).fill(4n);x[lab[0][3]]=34n;let all=[],partial=[];
for(let mode of [0,1]){let Y=x.slice();if(mode)Y[lab[1][0]]=3n;let frozen=new Set(),N=[],ds=[];for(let R of lab){let G=gram(R,Y),D=-det(G);ds.push(D.toString());if(D>0n)R.forEach(e=>frozen.add(e));else{assert(D===0n);let a=Array(9).fill(0n);E.forEach(([i,j],k)=>{a[R[k]]+=2n*((i+j)%2?-1n:1n)*det(G.filter((_,r)=>r!==i).map(row=>row.filter((_,c)=>c!==j)))});N.push(a)}}
let unique=N.filter((r,i)=>N.findIndex(s=>s.join()===r.join())===i);let free=Array.from({length:9},(_,i)=>i).filter(i=>!frozen.has(i));
assert(unique.length===(mode?1:2));assert(free.length===(mode?3:9));if(!mode){let i=lab[0][0],j=lab[1][0];assert(unique[0][i]!==0n&&unique[0][j]===0n&&unique[1][i]===0n&&unique[1][j]!==0n)}else{assert(unique[0][lab[0][0]]!==0n&&free.includes(lab[0][0]));assert(ds.filter(s=>s==="5760").length===2)}
let rec={mode,defectTimes16:ds,free,rank:unique.length,Wdim:free.length-unique.length,rows:unique.map(r=>r.map(String))};(mode?partial:all).push(rec)}
let links=[];for(let v=0;v<vr.size;v++){let faces=0,le=new Set();for(let t=0;t<4;t++)for(let j=0;j<4;j++)if(vert[t][j]===v){faces++;for(let k=0;k<6;k++)if(E[k].includes(j))le.add(lab[t][k]+":"+j)}assert(faces%2===0);let edges=3*faces/2,vertices=le.size;assert(vertices-edges+faces===2);links.push([vertices,edges,faces])}
console.log(JSON.stringify({labels:lab,vertexLabels:vert,links,F,all:all[0],partial:partial[0]}));
