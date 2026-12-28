"use strict";
const range=n=>Array.from({length:n},(_,i)=>i);
const pop=x=>{let n=0;while(x){n++;x&=x-1;}return n;};
function prod(lists){let a=[[]];for(const xs of lists)a=a.flatMap(p=>xs.map(x=>[...p,x]));return a;}
const bit=(x,i)=>x>>i&1;
let seed=292912;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/2**32*n);};
let supports=0,closed=0,partialChecks=0,forcedChecks=0,gateChecks=0,externalChecks=0,degreeRank=0,indGraphs=0,diamPairs=0;
function pairPresent(S,i,a,j,b){return S.some(x=>bit(x,i)===a&&bit(x,j)===b);}
function literalConsistent(S,P){return S.length>0&&P.every(([i,a])=>P.every(([j,b])=>pairPresent(S,i,a,j,b)));}
for(let n=1;n<=4;n++){
 const N=1<<n,U=range(N),allP=prod(range(n).map(()=>[-1,0,1])).map(a=>a.flatMap((v,i)=>v<0?[]:[[i,v]]));
 for(let sm=1;sm<1<<N;sm++){
  const S=U.filter(x=>sm>>x&1);supports++;
  let is=true;outer:for(const a of S)for(const b of S)for(const c of S)if(!(sm>>((a&b)|(a&c)|(b&c))&1)){is=false;break outer;}
  const reconstruct=U.filter(x=>literalConsistent(S,range(n).map(i=>[i,bit(x,i)])));
  if(is!==(reconstruct.length===S.length))throw Error("2-decomposability");
  if(!is)continue;closed++;
  const K=new Map();for(let i=0;i<n;i++){
   let s=S.map(x=>bit(x,i)^bit(S[0],i)).join("");if(s.includes("1")&&!K.has(s))K.set(s,i);
  }
  const J=[...K.values()],T=S.map(x=>J.reduce((r,i,j)=>r|((bit(x,i)^bit(S[0],i))<<j),0)),k=J.length;
  const le=(i,j)=>T.every(x=>!bit(x,j)||bit(x,i)); // selecting j implies i
  for(let r=0;r<=k;r++){
   const keys=new Set();for(let a=0;a<1<<k;a++)if(pop(a)<=r){let f=T.filter(x=>(x&a)===a);if(f.length)keys.add(f.reduce((a,b)=>a&b));}
   let count=T.filter(b=>range(k).filter(i=>bit(b,i)&&!range(k).some(j=>j!==i&&bit(b,j)&&le(i,j))).length<=r).length;
   if(keys.size!==count)throw Error("antichain degree rank");degreeRank++;
  }
  for(const P of allP){
   const F=S.filter(x=>P.every(([i,a])=>bit(x,i)===a)),yes=literalConsistent(S,P);
   if(Boolean(F.length)!==yes)throw Error("partial Helly");partialChecks++;
   if(!yes)continue;
   const forced=range(n).map(i=>[0,1].filter(a=>!literalConsistent(S,[...P,[i,1-a]])));
   for(let i=0;i<n;i++){let want=[0,1].filter(a=>F.every(x=>bit(x,i)===a));if(forced[i].join()!=want.join())throw Error("forced");forcedChecks++;}
   // all internal gates, arbitrary positive axis weights.
   const weights=range(n).map(i=>i+1);
   const d=(x,y)=>weights.reduce((s,v,i)=>s+(bit(x^y,i)?v:0),0);
   for(const x of S){
    let g=x;for(let i=0;i<n;i++)if(forced[i].length)g=(g&~(1<<i))|(forced[i][0]<<i);
    if(!F.includes(g)||F.some(y=>d(x,y)!==d(x,g)+d(g,y))||F.filter(y=>d(x,y)===d(x,g)).length!==1)throw Error("gate");gateChecks++;
   }
   // Exact external projection against brute weighted independent sets of keepable literals.
   if(n<=3||rnd(10)===0)for(const x of U){
    const eligible=range(n).filter(i=>literalConsistent(S,[...P,[i,bit(x,i)]]));
    let best=0;for(let m=0;m<1<<eligible.length;m++){
     const chosen=eligible.filter((_,j)=>m>>j&1);
     if(chosen.every(i=>chosen.every(j=>pairPresent(S,i,bit(x,i),j,bit(x,j)))))best=Math.max(best,chosen.reduce((s,i)=>s+weights[i],0));
    }
    if(Math.min(...F.map(y=>d(x,y)))!==weights.reduce((s,v)=>s+v,0)-best)throw Error("MWIS projection");externalChecks++;
   }
  }
 }
}
for(let n=1;n<=5;n++){
 const edges=range(n).flatMap(i=>range(n).flatMap(j=>i<j?[[i,j]]:[]));
 for(let m=0;m<1<<edges.length;m++){
  const E=edges.filter((_,i)=>m>>i&1),S=range(1<<n).filter(x=>E.every(([i,j])=>!(bit(x,i)&&bit(x,j)))),alpha=Math.max(...S.map(pop));
  const H=[...S,...range(1<<(n+1)).slice(1).map(x=>x<<n)];
  let d=0;for(let x of H)for(let y of H){d=Math.max(d,pop(x^y));diamPairs++;}
  if(d!==n+1+alpha)throw Error("diam reduction");indGraphs++;
 }
}
console.log({supports,closed,partialChecks,forcedChecks,gateChecks,externalChecks,degreeRank,indGraphs,diamPairs});
