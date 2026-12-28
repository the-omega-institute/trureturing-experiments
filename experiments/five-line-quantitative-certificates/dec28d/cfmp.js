// Exact finite CFMP saturation and 3-tet pairing replay (Node JS).
"use strict";
const assert=(b)=>{if(!b)throw Error("assert")};
let seed=394773;const rng=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0};
let generated=0,capacity=0,valid=0,strict=0,leak7=0,leak8=0,repeated=0,repeatStrict=0;
const corners=[[0,1,2],[0,4,5],[1,3,5],[2,3,4]];
function sumLt1(terms){let p=0n,q=1n;for(let [a,b] of terms){p=p*BigInt(b)+BigInt(a)*q;q*=BigInt(b)}return p<q}
for(let it=0;it<60000;it++){
 const T=4+rng()%17,E=1+rng()%Math.max(1,T-1),F=1+rng()%T;
 let A=Array.from({length:T},()=>Array(6).fill(-1)),mark=Array.from({length:T},()=>Array(6).fill(false)),p=Array(E).fill(0),degs=Array(E).fill(0),ord=Array(E).fill(0);
 const unit=[];for(let t=0;t<F;t++){let j=rng()%3;mark[t][j]=mark[t][j+3]=true;unit.push([t,j],[t,j+3])}
 if(unit.length>2*E)continue;generated++;
 let wantRepeat=(it%5===0);
 if(wantRepeat){for(let t=0;t<F;t++){let opts=p.map((v,i)=>v===0?i:-1).filter(x=>x>=0);if(!opts.length)break;let e=opts[rng()%opts.length],j=mark[t].findIndex(Boolean);A[t][j]=A[t][j+3]=e;p[e]=2}}
 else {for(let[t,j]of unit){let opts=p.map((v,i)=>v<2?i:-1).filter(x=>x>=0);if(!opts.length)break;let e=opts[rng()%opts.length];A[t][j]=e;p[e]++}}
 if(unit.some(([t,j])=>A[t][j]<0))continue;
 for(let t=0;t<T;t++)for(let j=0;j<6;j++)if(A[t][j]<0){let opts=p.map((v,e)=>t<F||v<2?e:-1).filter(x=>x>=0);if(!opts.length){A[t][j]=0;continue}A[t][j]=opts[rng()%opts.length]}
 for(let t=0;t<T;t++)for(let j=0;j<6;j++){let e=A[t][j];degs[e]++;if(t>=F)ord[e]++}
 if(p.some((v,e)=>(v===2)!==(ord[e]===0)))continue;capacity++;
 let good=true;for(let t=F;t<T;t++)for(let C of corners)if(!sumLt1(C.map(j=>[2-p[A[t][j]],ord[A[t][j]]])))good=false;
 if(!good)continue;valid++;
 let s=p.filter(x=>x===1).length,z=p.filter(x=>x===2).length,g=0;
 for(let t=0;t<F;t++){let j=mark[t].findIndex(Boolean);if(A[t][j]!==A[t][j+3])g++}
 assert(2*F===2*z+s);assert(p.reduce((sum,x,e)=>sum+(x===2?degs[e]:x===1?1:0),0)<=6*F);assert(s<=2*g);
 let d=Math.min(...degs);if(d>=7){assert(F<=5*g);leak7++}if(d>=8){assert(F<=3*g);leak8++}
 let bstrict=true;for(let t=0;t<T;t++)for(let C of corners)if(!sumLt1(C.map(j=>[2,degs[A[t][j]]])))bstrict=false;
 if(bstrict)strict++;if(g===0){repeated++;if(bstrict)repeatStrict++;assert(!bstrict)}
}
console.log({generated,capacity,valid,strict,leak7,leak8,repeated,repeatStrict});
const pairings=[
[2,2,1,1,[2,3,1,0]],[2,3,0,3,[0,1,2,3]],
[1,2,0,0,[3,2,0,1]],[0,2,1,3,[1,0,3,2]],
[0,1,2,0,[1,0,2,3]],[1,0,2,1,[1,0,2,3]]];
const edges=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],ep=(u,v)=>edges.findIndex(([x,y])=>(x===u&&y===v)||(x===v&&y===u));
const init=n=>Array.from({length:n},(_,i)=>i);
let c=init(12),v=init(36),g=init(18),par=Array(18).fill(0),seen=new Set();
function f(p,i){if(p[i]===i)return i;return p[i]=f(p,p[i])}
function u(p,i,j){p[f(p,i)]=f(p,j)}
function find(i){if(g[i]===i)return [i,0];let[r,p]=find(g[i]);par[i]^=p;g[i]=r;return[r,par[i]]}
function union(i,j,w){let[a,x]=find(i),[b,y]=find(j);if(a===b){assert((x^y)===w);return}g[a]=b;par[a]=x^y^w}
for(const [t,ff,s,gg,p] of pairings){
 assert(!seen.has(4*t+ff)&&!seen.has(4*s+gg)&&p[ff]===gg);seen.add(4*t+ff);seen.add(4*s+gg);
 for(let i=0;i<4;i++)if(i!==ff)u(c,4*t+i,4*s+p[i]);
 for(let j=0;j<6;j++){
 const[a,b]=edges[j];if(a===ff||b===ff)continue;const a2=p[a],b2=p[b],j2=ep(a2,b2);
 union(6*t+j,6*s+j2,a2>b2?1:0);
 u(v,12*t+2*j,12*s+2*j2+(a2>b2?1:0));u(v,12*t+2*j+1,12*s+2*j2+(a2>b2?0:1))
 }
}
assert(seen.size===12);
const idx=g.map((_,i)=>find(i)[0]),deg={};idx.forEach(x=>deg[x]=(deg[x]||0)+1);
assert(Object.values(deg).sort((a,b)=>a-b).join(",")==="6,12");
for(let t=0;t<3;t++){
 assert([0,1,2].every(i=>idx[6*t+i]===idx[6*t+i+3]));
 assert(corners.every(C=>sumLt1(C.map(j=>[2,deg[idx[6*t+j]]]))));
}
const cc=c.map((_,i)=>f(c,i)),vv=v.map((_,i)=>f(v,i)),table={};
for(let i=0;i<12;i++){
 let root=cc[i];if(!table[root])table[root]={triangles:0,linkVertices:new Set()};table[root].triangles++;
 let t=Math.floor(i/4),a=i%4;
 for(let j=0;j<6;j++){const[x,y]=edges[j];if(x===a)table[root].linkVertices.add(vv[12*t+2*j]);if(y===a)table[root].linkVertices.add(vv[12*t+2*j+1]);}
}
let summary=Object.values(table).map(x=>({triangles:x.triangles,edges:3*x.triangles/2,vertices:x.linkVertices.size,euler:x.linkVertices.size-x.triangles/2}));
assert(summary.length===1&&summary[0].euler===-2);console.log({faces:seen.size,deg,idx,summary,edgeOrientationConsistent:true,pairings});
