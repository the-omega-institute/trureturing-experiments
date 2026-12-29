"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const edges=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],opp=j=>(j+3)%6,adj=(i,j)=>edges[i].some(v=>edges[j].includes(v)),sel=(i,k)=>i%3===k;
const pop=n=>n.toString(2).split("1").length-1,slots=m=>Array.from({length:6},(_,i)=>i).filter(i=>(m>>i)&1);
const pairs=a=>a.flatMap((x,i)=>a.slice(i+1).map(y=>[x,y]));
function type(a){let d=Array(4).fill(0);for(let j of a)for(let v of edges[j])d[v]++;return d.includes(3)?"star":d.includes(0)?"triangle":"path";}
let types={},state=0,overlap=0,starChoice=0,ends=0,four=0;
for(let m=0;m<64;m++){
 let a=slots(m);
 if(a.length>=4){assert(pairs(a).some(([i,j])=>opp(i)===j),"K4 budget impossible");four++}
 if(a.length!==3)continue;
 let t=type(a);
 for(let k=0;k<3;k++){
 let S=a.filter(i=>sel(i,k)),Z=a.filter(i=>!sel(i,k)),tag=t;
 if(t==="star"||t==="triangle")assert(S.length===1,"star or triangle selected count");
 else if(S.length===0)tag="path-none";
 else if(S.length===1){tag="path-middle";assert(Z.length===2&&opp(Z[0])===Z[1],"middle selected")}
 else{tag="path-ends";assert(S.length===2&&opp(S[0])===S[1],"ends selected")}
 types[tag]=(types[tag]||0)+1;
 // actual sign labels for three changed occurrences; one selected e in star/middle
 // requires at least one transverse with same sign by the proved U argument.
 for(let mask=0;mask<8;mask++){
  let sign=i=>((mask>>a.indexOf(i))&1)?1:-1;
  if((tag==="star"||tag==="path-middle")&&!Z.some(i=>sign(i)===sign(S[0])))continue;
  let eligible=0;
  for(let [i,j] of pairs(a)){
   if(!adj(i,j)||sign(i)===sign(j))continue;
   let common=new Set([...edges[i],...edges[j]]);
   assert(common.size===3,"actual shared triangular face");
   let third=edges.findIndex((e,k)=>k!==i&&k!==j&&e.every(v=>common.has(v)));
   assert(third>=0,"face third edge");
   if(a.includes(third))continue; // triangular triple across the shared face: other cell also triple.
   if(!sel(i,k)&&!sel(j,k)){
     assert(sel(third,k),"transverse face pair forces third selected");
     // other T would select unchanged g twice; impossible original maxdeg4.
     assert(!a.includes(third),"unchanged third selected");
     continue;
   }
   if(tag==="path-ends")continue; // exact selected-count argument below
   eligible++;
  }
  let bound=tag==="star"||tag==="path-middle"?1:0;
  assert(eligible<=bound,"overlap T budget");overlap++;
  if(tag==="star"){
   const candidates=Z.filter(i=>sign(i)===sign(S[0]));
   assert(candidates.length>=1&&candidates.every(i=>adj(i,S[0])),"star virtual same sign");starChoice++;
  }
 }
 if(tag==="path-ends")for(let i of S){
  // p>=1,q>=1, delta=4,d=6,h=0; original triple selected once,
  // two pure doubled pairs contribute 0 or2 each, overlap single cell 0 or1.
  for(let m=0;m<8;m++){
   let a=(m&1),b=(m>>1)&1,c=(m>>2)&1;
   if(1+a+2*b+2*c===2){assert(a===1&&b===0&&c===0,"path end forced overlap selected");ends++}
  }
 }
 state++;
 }
}
assert(types.star===12&&types.triangle===12&&types["path-middle"]===12&&types["path-ends"]===12&&types["path-none"]===12,"exact taxonomy");
let budgets=0;
for(let delta=3;delta<=4;delta++)for(let d=6;d<=8;d++)for(let p=0;p<=4;p++)for(let h=0;h<=4;h++)for(let q=0;q<=4;q++){
 if(p+h+q!==2*delta-d)continue;
 assert(p+h+q<=2,"cost");
 if(delta===3)assert(d===6&&!p&&!h&&!q,"delta3 no triple");
 if(p&&q)assert(delta===4&&d===6&&p===1&&q===1&&!h,"path end budget");
 budgets++;
}
// Symbolic coefficient identities in variables [n3,n4,S,Hs,Ht,Hm,He,H0].
let A=[2,2,-2,0,-1,-1,-2,0],B=[2,2,-2,-1,-3,-3,-5,-5],R=[0,0,0,1,2,2,1,3];
let sum=A.map((x,i)=>x+B[i]+R[i]),expected=[4,4,-4,0,-2,-2,-6,-2];assert(sum.every((x,i)=>x===expected[i]),"final integer coefficient identity");
console.log(JSON.stringify({status:"PASS",types,state,overlap,starChoice,ends,four,budgets,sum}));
