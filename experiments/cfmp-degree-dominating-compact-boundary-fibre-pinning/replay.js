"use strict";
const assert=(p,m)=>{if(!p)throw Error(m)};
const K=(a,b)=>a<b?a+","+b:b+","+a;
const pairs=a=>a.flatMap((u,i)=>a.slice(i+1).map(v=>K(u,v)));
function verify(tets,unknown){
 let U=new Set(unknown),star=new Map(unknown.map(e=>[e,[]])),face=new Map(),pair=new Map();
 for(let T of tets){
 assert(new Set(T).size===4,"simplex");for(let i=0;i<4;i++){let k=T.filter((_,j)=>i!==j).slice().sort((a,b)=>a-b).join(",");face.set(k,(face.get(k)||0)+1)}
 let w=pairs(T).filter(e=>U.has(e));for(let e of w)star.get(e).push(w);
 for(let i=0;i<w.length;i++)for(let j=i+1;j<w.length;j++){let e=w[i],f=w[j],k=[e,f].sort().join(";");if(!pair.has(k))pair.set(k,[]);pair.get(k).push(e.split(",").some(v=>f.split(",").includes(v)))}
 }
 assert([...face.values()].every(x=>x===2),"closed simplicial faces");
 for(let [k,L] of pair){assert(L.length<=2&&(!L.includes(false)||L.length===1),"adjacent vs opposite caps")}
 let nosingle=0,triple=0,maxGraph=0,maxValence=0;
 for(let [e,L] of star){
 const neighbors=new Set(L.flat().filter(f=>f!==e));assert(L.length>=2*neighbors.size,"degree domination");maxGraph=Math.max(maxGraph,neighbors.size);maxValence=Math.max(maxValence,L.length);
 if(L.some(w=>w.length>=3))triple++;
 if(!L.some(w=>w.length===1)){nosingle++;assert(L.length===2*neighbors.size&&L.every(w=>w.length===2),"exact no-singleton incidence");
 for(let f of neighbors){let q=pair.get([e,f].sort().join(";"));assert(q.length===2&&q.every(x=>x),"same adjacent pair doubled")}
 }
 }
 return {nosingle,triple,maxGraph,maxValence};
}
let join=0,non=0,maxGraph=0,checked=0;
for(let m=3;m<=12;m++)for(let n=4;n<=24;n+=2){
 let tets=[];for(let i=0;i<m;i++)for(let j=0;j<n;j++)tets.push([i,(i+1)%m,m+j,m+(j+1)%n]);
 let U=[K(0,1),...Array.from({length:n/2},(_,j)=>K(0,m+2*j))];
 let q=verify(tets,U);assert(q.nosingle===1&&q.maxGraph===n/2&&q.maxValence===n,"join explicit no-singleton owner");
 join++;non+=q.nosingle;maxGraph=Math.max(maxGraph,q.maxGraph);checked+=tets.length;
}
// Boundary of 4-simplex, keep face tetrahedron [0,1,2,3], raise old edge
// degrees by stellar subdivisions of OTHER incident tetrahedra. Pair co-incidence never increases.
let K4=0,tri=0,allMarks=0,maxTets=0;
let base=Array.from({length:5},(_,i)=>[0,1,2,3,4].filter(j=>i!==j)),edges=pairs([0,1,2,3]);
for(let mask=1;mask<64;mask++){
 let U=edges.filter((_,j)=>(mask>>j)&1),tets=base.map(T=>T.slice()),fresh=5;
 for(let e of U){
  let [u,v]=e.split(",").map(Number),want=2*(U.length-1);
  while(tets.filter(T=>T.includes(u)&&T.includes(v)).length<want){
   let j=tets.findIndex(T=>T.includes(4)||T.some(x=>x>=5)?T.includes(u)&&T.includes(v):false);
   assert(j>=0,"non-protected tet available");let T=tets[j],p=fresh++;
   tets.splice(j,1,...T.map((_,i)=>[p,...T.filter((_,k)=>k!==i)]));
  }
 }
 let q=verify(tets,U);
 if(U.length===4){assert(q.triple===4&&q.nosingle===0,"K4 all singleton");K4++;}
 if(U.length===3){assert(q.triple===3&&q.nosingle===0,"triangle all singleton");tri++;}
 allMarks++;maxTets=Math.max(maxTets,tets.length);
}
console.log(JSON.stringify({status:"PASS",join,non,maxGraph,checked,K4,tri,allMarks,maxTets}));
