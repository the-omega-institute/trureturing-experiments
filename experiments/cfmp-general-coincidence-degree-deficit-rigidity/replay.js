"use strict";
const assert=(p,m)=>{if(!p)throw Error(m)};
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],opp=i=>(i+3)%6;
const aSet=m=>Array.from({length:6},(_,i)=>i).filter(i=>(m>>i)&1);
const pairs=a=>a.flatMap((i,k)=>a.slice(k+1).map(j=>[i,j]));
function shape(a){let d=[0,0,0,0];for(let i of a)for(let v of E[i])d[v]++;return d.includes(3)?"star":d.includes(0)?"triangle":"path";}
let panels=0,by={},max={},face=0,charge=0;
for(let mask=0;mask<64;mask++){
 let a=aSet(mask),k=a.length;if(k<3)continue;
 let o=pairs(a).filter(([i,j])=>opp(i)===j).length;assert(o>=k-3,"opposite pairs capacity");
 for(let mark=0;mark<3;mark++){
 let selected=a.filter(i=>i%3===mark),trans=a.filter(i=>i%3!==mark),s=selected.length,name=k===3?shape(a):String(k);
 if(name==="path")name=s===0?"path-none":s===1?"path-middle":"path-ends";
 for(let sm=0;sm<(1<<k);sm++){
 let sign=i=>((sm>>a.indexOf(i))&1)?1:-1;
 if((name==="star"||name==="path-middle")&&!trans.some(j=>sign(j)===sign(selected[0])))continue;
 if(name==="path-ends"&&sign(selected[0])===sign(selected[1])&&sign(trans[0])!==sign(selected[0]))continue;
 let b=name==="triangle"?0:selected.reduce((z,i)=>z+trans.filter(j=>sign(i)!==sign(j)).length,0);
 let c=k*(3-k)-2*s-2*o+2*b;
 let limit=name==="star"?0:name==="triangle"||name==="path-middle"||name==="path-none"?-2:name==="path-ends"?-4:k===4?-2:k===5?-6:-12;
 assert(c<=limit,"cell coefficient");panels++;by[name]=(by[name]||0)+1;max[name+s]=Math.max(max[name+s]??-100,c);
 }
 }}
// Literal face third edge identity for any adjacent transverse pair in a tetra.
for(let mark=0;mark<3;mark++)for(let [i,j] of pairs(aSet(63))){
 let U=new Set([...E[i],...E[j]]);if(U.size!==3||i%3===mark||j%3===mark)continue;
 let g=E.findIndex((e,k)=>k!==i&&k!==j&&e.every(v=>U.has(v)));
 assert(g>=0&&g%3===mark,"face third selected");face++;
}
// Actual common face injectivity per fixed e across arbitrary simplicial vertex labels.
const K=(a,b)=>a<b?a+","+b:b+","+a;
for(let n=4;n<=15;n++){
 let edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 for(let e of edges){
 let M=new Map();for(let f of edges){if(K(...e)===K(...f))continue;
 let union=[...new Set([...e,...f])];if(union.length!==3)continue;
 let g=pairs(union).map(x=>K(...x)).filter(x=>x!==K(...e)&&x!==K(...f))[0];assert(g!==undefined,"third edge");assert(!M.has(g),"spare-neighbor charge injective");M.set(g,K(...f));charge++;
 }}
}
console.log(JSON.stringify({status:"PASS",panels,by,max,face,charge}));
