const U=[1,0],V=[0,1],Z=[1,1],neg=x=>x.map(v=>-v),add=(a,b)=>a.map((x,i)=>x+b[i]);
const basis=[[U,V],[U,neg(V)],[Z,neg(V)],[Z,V],[Z,neg(U)],[Z,U]];
const cells=basis.map(([u,v])=>[[0,0],add(u,v),u,v]);
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]];
function assert(b){if(!b)throw Error("control")}
function dsu(n){let p=Array.from({length:n},(_,i)=>i);let get=i=>p[i]===i?i:(p[i]=get(p[i]));return {get,join:(i,j)=>p[get(i)]=get(j)}}
function face(t,f){return cells[t].map((p,i)=>({p,i})).filter(a=>a.i!==f)}
function match(t,f,s,g){let A=face(t,f),B=face(s,g);for(let b of B){let d=b.p.map((x,i)=>x-A[0].p[i]);let p=Array(4).fill(-1);p[f]=g;for(let a of A){let x=B.find(c=>c.p.every((v,i)=>v===a.p[i]+d[i]));if(x)p[a.i]=x.i}if(p.every(x=>x>=0))return p}return null}
let S=dsu(36),C=dsu(24),O=dsu(72),pairs=[],checks=0,sg=[1,-1,-1,1,1,-1];
for(let t=0;t<6;t++){let s=(t+1)%6,used=new Set();for(let f of [0,1]){let cand=[2,3].map(g=>[g,match(t,f,s,g)]).filter(x=>x[1]);assert(cand.length===1);let [g,p]=cand[0];assert(!used.has(g));used.add(g);let inversions=p.reduce((n,a,i)=>n+p.slice(i+1).filter(b=>b<a).length,0);assert(sg[t]*(-1)**inversions===-sg[s]);pairs.push([t,f,s,g,p]);for(let i=0;i<4;i++)if(i!==f)C.join(4*t+i,4*s+p[i]);for(let j=0;j<6;j++){let [a,b]=E[j];if(a===f||b===f)continue;let a1=p[a],b1=p[b],k=E.findIndex(([x,y])=>(x===a1&&y===b1)||(x===b1&&y===a1));assert(k>=0);S.join(6*t+j,6*s+k);let flip=E[k][0]!==a1?1:0;O.join(12*t+2*j,12*s+2*k+flip);O.join(12*t+2*j+1,12*s+2*k+1-flip);checks++}}}
let ids=new Map(),L=Array.from({length:6},(_,t)=>Array.from({length:6},(_,j)=>{let r=S.get(6*t+j);if(!ids.has(r))ids.set(r,ids.size);return ids.get(r)}));assert(ids.size===6);
let deg=Array(6).fill(0),pi=Array(6).fill(0),length=Array(6).fill(0n);for(let t=0;t<6;t++)for(let j=0;j<6;j++){let e=L[t][j];deg[e]++;if(j===0||j===3)pi[e]++;let v=(t%2===0?j===3:j===0)?17n:2n;assert(length[e]===0n||length[e]===v);length[e]=v;assert(O.get(12*t+2*j)!==O.get(12*t+2*j+1))}
assert(pi.every(x=>x===2));let corners=new Set(Array.from({length:24},(_,i)=>C.get(i)));assert(corners.size===1);let ov=new Set(Array.from({length:72},(_,i)=>O.get(i)));assert(ov.size===12);assert(12-36+24===0);
function det(A){if(!A.length)return 1n;return A[0].reduce((z,v,j)=>z+(j%2?-1n:1n)*v*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0n)}
let normals=[];for(let R of L){let G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1n:0n));E.forEach(([i,j],k)=>G[i][j]=G[j][i]=-length[R[k]]);assert(det(G)===0n);let a=Array(6).fill(0n);E.forEach(([i,j],k)=>a[R[k]]+=2n*((i+j)%2?-1n:1n)*det(G.filter((_,r)=>r!==i).map(r=>r.filter((_,c)=>c!==j))));normals.push(a);for(let j=0;j<6;j++){assert(j===0||j===3?a[R[j]]<0n:true)}}
let groups=[];for(let a of normals)if(!groups.some(b=>a.join()===b.join()))groups.push(a);assert(groups.length===3);assert(groups.every(a=>normals.filter(b=>a.join()===b.join()).length===2));let high=length.map((x,i)=>x===17n?i:-1).filter(i=>i>=0);assert(high.length===3);for(let a of groups)assert(high.filter(i=>a[i]!==0n).length===1);for(let i of high)assert(groups.filter(a=>a[i]!==0n).length===1);
console.log(JSON.stringify({cells,pairs,L,deg,pi,length:length.map(String),checks,link:[ov.size,36,24],groups:groups.map(a=>a.map(String)),normalRank:3,Wdim:3}));
// A two-sheet branched face-pair lift: interchange sheet only across t0 face0.
const n=12,SS=dsu(n*6),CC=dsu(n*4),OO=dsu(n*12);
for(let [t,f,s,g,p] of pairs)for(let h=0;h<2;h++){let a=2*t+h,b=2*s+(h^(t===0&&f===0?1:0));for(let i=0;i<4;i++)if(i!==f)CC.join(4*a+i,4*b+p[i]);for(let j=0;j<6;j++){let [u,v]=E[j];if(u===f||v===f)continue;let u1=p[u],v1=p[v],k=E.findIndex(([x,y])=>(x===u1&&y===v1)||(x===v1&&y===u1));SS.join(6*a+j,6*b+k);let flip=E[k][0]!==u1?1:0;OO.join(12*a+2*j,12*b+2*k+flip);OO.join(12*a+2*j+1,12*b+2*k+1-flip)}}
let rid=new Map(),LL=Array.from({length:n},(_,t)=>Array.from({length:6},(_,j)=>{let r=SS.get(6*t+j);if(!rid.has(r))rid.set(r,rid.size);return rid.get(r)}));assert(rid.size===9);let dd=Array(9).fill(0),pp=Array(9).fill(0),xx=Array(9).fill(0n);for(let t=0;t<n;t++)for(let j=0;j<6;j++){let e=LL[t][j],bt=Math.floor(t/2);dd[e]++;if(j===0||j===3)pp[e]++;let v=(bt%2===0?j===3:j===0)?17n:2n;assert(xx[e]===0n||xx[e]===v);xx[e]=v;assert(OO.get(12*t+2*j)!==OO.get(12*t+2*j+1))}
assert(pp.every(x=>x===2||x===4));assert(pp.filter(x=>x===4).length===3);let cv=new Set(Array.from({length:48},(_,i)=>CC.get(i))),ovv=new Set(Array.from({length:144},(_,i)=>OO.get(i)));assert(cv.size===1&&ovv.size===18);assert(18-72+48===-6);
let A=[];for(let R of LL){let G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1n:0n));E.forEach(([i,j],k)=>G[i][j]=G[j][i]=-xx[R[k]]);assert(det(G)===0n);let a=Array(9).fill(0n);E.forEach(([i,j],k)=>a[R[k]]+=2n*((i+j)%2?-1n:1n)*det(G.filter((_,r)=>r!==i).map(r=>r.filter((_,c)=>c!==j))));if(!A.some(b=>a.join()===b.join()))A.push(a)}
function rank(A){A=A.map(r=>r.slice());let k=0;for(let j=0;j<A[0].length&&k<A.length;j++){let i=A.findIndex((r,i)=>i>=k&&r[j]!==0n);if(i<0)continue;[A[k],A[i]]=[A[i],A[k]];for(let i=k+1;i<A.length;i++){let b=A[i][j],a=A[k][j];if(b)for(let l=j;l<A[i].length;l++)A[i][l]=a*A[i][l]-b*A[k][l]}k++}return k}
assert(A.length===6&&rank(A)===6);
console.log(JSON.stringify({branched:{labels:LL,deg:dd,pi:pp,cosh:xx.map(String),link:[ovv.size,72,48],genus:4,groups:A.map(a=>a.map(String)),rank:rank(A),Wdim:9-rank(A)}}));

