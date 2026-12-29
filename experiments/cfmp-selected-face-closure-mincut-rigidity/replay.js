"use strict";
const assert=(p,m)=>{if(!p)throw Error(m)},K=(a,b)=>a<b?a+","+b:b+","+a,pairs=a=>a.flatMap((x,i)=>a.slice(i+1).map(y=>K(x,y))),comb=a=>a.flatMap((x,i)=>a.slice(i+1).map(y=>[x,y])),key=T=>T.slice().sort((a,b)=>a-b).join(",");
function stellate(tets,U,desired,protectedKeys){
 let next=1+Math.max(...tets.flat());
 for(let e of U){let [u,v]=e.split(",").map(Number);
 while(tets.filter(T=>T.includes(u)&&T.includes(v)).length<desired){
 let i=tets.findIndex(T=>T.includes(u)&&T.includes(v)&&!protectedKeys.has(key(T)));assert(i>=0,"exterior subdivision");
 let T=tets[i],p=next++;tets.splice(i,1,...T.map((_,j)=>[p,...T.filter((_,k)=>k!==j)]));
 }}
}
function markPairs(T){let [p,q,r,s]=T;return [[K(p,q),K(r,s)],[K(p,r),K(q,s)],[K(p,s),K(q,r)]]}
function assign(tets,U,forced=new Map()){
 const n=U.length,pow=Array.from({length:n},(_,i)=>3**i),target=3**n-1,index=new Map(U.map((e,i)=>[e,i]));
 let dp=new Map([[0,null]]),hist=[];
 for(let T of tets){let next=new Map(),P=markPairs(T),want=forced.get(key(T));for(let [z] of dp)for(let Pj=0;Pj<3;Pj++){
 if(want!==undefined&&!P[Pj].includes(want))continue;
 let zz=z,ok=true;for(let e of P[Pj])if(index.has(e)){let i=index.get(e);if(Math.floor(z/pow[i])%3===2){ok=false;break}zz+=pow[i]}
 if(ok&&!next.has(zz))next.set(zz,[z,Pj]);
 }hist.push(next);dp=next;}
 if(!dp.has(target))return null;
 let marks=[],z=target;for(let i=tets.length-1;i>=0;i--){let [p,j]=hist[i].get(z);marks.push(markPairs(tets[i])[j]);z=p;}assert(z===0,"backtrace");return marks.reverse();
}
function actual(tets,U,marks){
 const index=new Map(U.map((e,i)=>[e,i])),n=U.length,d=Array(n).fill(0),sel=Array.from({length:n},()=>[]),H=new Map(),faces=new Map();
 tets.forEach((Q,t)=>{
 for(let i=0;i<4;i++){let k=key(Q.filter((_,j)=>j!==i));faces.set(k,(faces.get(k)||0)+1)}
 let V=pairs(Q).filter(e=>index.has(e)).map(e=>index.get(e));
 for(let e of V){d[e]++;if(marks[t].includes(U[e]))sel[e].push(t);}
 for(let [e,f] of comb(V)){let k=K(e,f);if(!H.has(k))H.set(k,[]);H.get(k).push(t)}
 });
 assert([...faces.values()].every(x=>x===2),"closed faces");assert(sel.every(l=>l.length===2),"exact two selected");
 for(let [k,L] of H){let [e,f]=k.split(",").map(Number),a=U[e].split(","),b=U[f].split(",");assert(L.length<=2&&(!a.some(x=>b.includes(x))?L.length===1:true),"pair cap")}
 let eligible=[],alloc=new Set();
 for(let g=0;g<n;g++){let [i,j]=sel[g],f=tets[i].filter(v=>tets[j].includes(v));if(f.length!==3||!pairs(f).includes(U[g]))continue;
 let other=pairs(f).filter(e=>e!==U[g]);if(!other.every(e=>index.has(e)))continue;
 let [e,h]=other.map(e=>index.get(e));eligible.push([g,e,h]);
 for(let v of [e,h]){let k=K(g,v);assert(H.has(k)&&!alloc.has(k),"disjoint allocated actual pair");alloc.add(k);}
 }
 let F=[...H.keys()].filter(k=>!alloc.has(k)).map(k=>k.split(",").map(Number)).concat(eligible.map(a=>a.slice()));
 return {n,d,H,eligible,F};
}
function flow(A,s,t){let val=0,N=A.length;for(;;){let par=Array(N).fill(-1),Q=[s];par[s]=s;
 for(let i=0;i<Q.length&&par[t]===-1;i++)for(let j=0;j<N;j++)if(A[Q[i]][j]>0&&par[j]===-1){par[j]=Q[i];Q.push(j)}
 if(par[t]===-1)return val;let cap=1e9;for(let v=t;v!==s;v=par[v])cap=Math.min(cap,A[par[v]][v]);for(let v=t;v!==s;v=par[v]){A[par[v]][v]-=cap;A[v][par[v]]+=cap;}val+=cap;
 }}
let supports=0,cases=0,triples=0,positive=0,maxTets=0,forcedChecks=0;
function verify(a){
 let {n,d,H,eligible,F}=a,w=d.map((v,i)=>2*F.filter(f=>f.includes(i)).length-(v-2)),best=-Infinity,defects=[];
 for(let mask=0;mask<(1<<n);mask++){
 let inC=e=>(mask>>e)&1;
 let E=[...H.keys()].filter(k=>k.split(",").map(Number).every(inC)).length,B=eligible.filter(([g,e,f])=>!inC(g)&&inC(e)&&inC(f)).length;
 let reward=F.reduce((z,f)=>z+Math.max(0,f.filter(inC).length-1),0);assert(E+B===reward,"exact reward identity");
 let cost=d.reduce((z,v,e)=>z+(inC(e)?v-2:0),0),def=2*(E+B)-cost;
 let closure=w.reduce((z,v,e)=>z+(inC(e)?v:0),0)-2*F.filter(f=>f.some(inC)).length;assert(def===closure,"closure exact");
 defects.push(def);best=Math.max(best,def);supports++;
 }
 let P=w.reduce((z,v)=>z+Math.max(0,v),0),N=n+F.length+2,s=N-2,t=N-1,mat=Array.from({length:N},()=>Array(N).fill(0));
 w.forEach((v,i)=>{if(v>0)mat[s][i]=v;if(v<0)mat[i][t]=-v;});
 F.forEach((f,j)=>{mat[n+j][t]=2;for(let i of f)mat[i][n+j]=P+1;});
 assert(P-flow(mat.map(row=>row.slice()),s,t)===best,"exact mincut vs subsets");
 // exact forced and pinned owner cases. Large capacity > all finite weights.
 const L=w.reduce((z,v)=>z+Math.abs(v),0)+2*F.length+1;
 for(let e=0;e<n;e++)for(let p=-1;p<n;p++)if(p!==e){
   let B=mat.map(row=>row.slice());F.forEach((f,j)=>{for(let i of f)B[i][n+j]=L;});
   B[s][e]+=L;if(p>=0)B[p][t]+=L;
   let want=-Infinity;for(let k=0;k<defects.length;k++)if((k>>e&1)&&(p<0||!(k>>p&1)))want=Math.max(want,defects[k]);
   assert(P-flow(B,s,t)===want,"forced/pinned mincut");forcedChecks++;
 }
 cases++;triples+=eligible.length;if(best>0)positive++;
 return best;
}
// Actual simplicial fan: pointwise criterion fails at center but stronger subset test passes.
let fan=[];for(let i=0;i<4;i++)for(let j=0;j<6;j++)fan.push([i,(i+1)%4,4+j,4+(j+1)%6]);
let FU=[K(0,1),...Array.from({length:5},(_,j)=>K(0,4+j))],P=new Set(fan.filter(T=>T.includes(0)&&T.includes(1)).map(key));stellate(fan,FU.slice(1),6,P);
let FM=assign(fan,FU);assert(FM!==null,"fan exact chosen marks");let fa=actual(fan,FU,FM),fd=fa.H.size;
assert(fa.d[0]===6&&[...fa.H.keys()].filter(k=>k.split(",").map(Number).includes(0)).length===5&&fd===9&&fa.eligible.length===0,"actual fan degree/graph/B");
assert(fa.d.every(x=>x>=6)&&verify(fa)===0,"strictly broader subset test");maxTets=Math.max(maxTets,fan.length);
// Actual eligible triangular face in boundary of 4-simplex; preserve both cells.
const base=Array.from({length:5},(_,i)=>[0,1,2,3,4].filter(j=>i!==j));
let tri=base.map(x=>x.slice()),TU=[K(0,1),K(0,2),K(1,2)],TP=new Set(tri.filter(T=>[0,1,2].every(v=>T.includes(v))).map(key));
stellate(tri,TU,6,TP);let forced=new Map([...TP].map(k=>[k,TU[0]])),TM=assign(tri,TU,forced);assert(TM!==null,"triangle marks");
let ta=actual(tri,TU,TM);assert(ta.eligible.length===1&&ta.eligible[0][0]===0,"actual selected face");verify(ta);maxTets=Math.max(maxTets,tri.length);
// All subsets of the six actual edges of one protected tetrahedron, various raised valences.
let E=pairs([0,1,2,3]),skip=0;
for(let mask=1;mask<64;mask++){
 let U=E.filter((_,i)=>(mask>>i)&1);
 for(let d of [3,6,8]){
 let T=base.map(x=>x.slice());stellate(T,U,d,new Set([key([0,1,2,3])]));
 let M=assign(T,U);if(!M){skip++;continue;}verify(actual(T,U,M));maxTets=Math.max(maxTets,T.length);
 }}
console.log(JSON.stringify({status:"PASS",cases,supports,triples,positive,maxTets,skip,forcedChecks,fanDegree:fa.d,fanEdges:fd,triangleEligible:ta.eligible}));
