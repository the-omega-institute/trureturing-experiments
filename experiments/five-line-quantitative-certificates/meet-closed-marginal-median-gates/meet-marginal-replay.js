"use strict";
const range=n=>Array.from({length:n},(_,i)=>i);
function prod(lists){let s=[[]];for(const a of lists)s=s.flatMap(p=>a.map(x=>[...p,x]));return s;}
const chain=n=>({n,le:(a,b)=>a<=b,meet:(a,b)=>Math.min(a,b)});
const M3={n:5,le:(a,b)=>a===b||a===0||b===4,meet:(a,b)=>a===b?a:a===4?b:b===4?a:0};
let seed=292913;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/2**32*n);};
const mod=(x,p)=>((x%p)+p)%p;
function rank(A,p){A=A.map(r=>r.map(x=>mod(x,p)));let n=A[0]?.length||0,k=0;for(let j=0;j<n&&k<A.length;j++){
 let i=A.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;[A[k],A[i]]=[A[i],A[k]];
 let inv=range(p).find(t=>mod(t*A[k][j],p)===1);A[k]=A[k].map(x=>mod(x*inv,p));
 for(let i=k+1;i<A.length;i++)if(A[i][j]){let t=A[i][j];A[i]=A[i].map((x,j)=>mod(x-t*A[k][j],p));}k++;
 }return k;}
let supports=0,closed=0,thresholds=0,empty=0,transforms=0,menuPanels=0,rankChecks=0,groupChecks=0,faceChecks=0,extensions=0;
for(const axes of [[chain(2),chain(2),chain(2)],[chain(2),chain(3)],[chain(3),chain(3)],[M3],[M3,chain(2)],[M3,M3]]){
 const P=prod(axes.map(a=>range(a.n))),n=P.length,d=axes.length,key=x=>x.join(",");
 const le=(a,b)=>a.every((v,i)=>axes[i].le(v,b[i]));
 const meet=(a,b)=>a.map((v,i)=>axes[i].meet(v,b[i]));
 let Ss=[];
 if(n<=10){for(let m=1;m<1<<n;m++)Ss.push(P.filter((_,i)=>m>>i&1));}
 else for(let trial=0;trial<500;trial++){
  let S=P.filter(()=>rnd(4)===0);if(!S.length)S=[P[rnd(n)]];let K=new Map(S.map(x=>[key(x),x])),old=-1;
  while(old!==K.size){old=K.size;for(const a of [...K.values()])for(const b of [...K.values()]){let c=meet(a,b);K.set(key(c),c);}}Ss.push([...K.values()]);
 }
 for(const S of Ss){supports++;const idx=new Map(S.map((x,i)=>[key(x),i]));if(!S.every(a=>S.every(b=>idx.has(key(meet(a,b))))))continue;closed++;
  // invert zeta via independent descending topological order (linear extension by # strict superiors).
  const order=range(S.length).sort((a,b)=>S.filter(x=>le(S[a],x)).length-S.filter(x=>le(S[b],x)).length);
  const zeta=w=>S.map(a=>S.reduce((z,b,j)=>z+(le(a,b)?w[j]:0),0));
  const inverse=f=>{let w=S.map(()=>0);for(const i of order)w[i]=f[i]-S.reduce((z,b,j)=>z+(i!==j&&le(S[i],b)?w[j]:0),0);return w;};
  for(let t=0;t<3;t++){let w=S.map(()=>rnd(101)-50),f=zeta(w);if(inverse(f).join()!=w.join())throw Error("zeta inverse");transforms++;
   let g=S.map(()=>rnd(6));if(zeta(inverse(g)).map(x=>mod(x,6)).join()!=g.join())throw Error("group inverse");groupChecks++;}
  const map=[];
  for(let mask=0;mask<1<<d;mask++){
   const F=range(d).filter(i=>mask>>i&1),A=prod(F.map(i=>range(axes[i].n)));
   const rows=[],keys=[];
   for(const a of A){let R=S.map(x=>Number(F.every((i,j)=>axes[i].le(a[j],x[i])))),T=S.filter((_,i)=>R[i]);thresholds++;rows.push(R);
    if(!T.length){keys.push(-1);empty++;continue;}let b=T.reduce(meet),i=idx.get(key(b));if(i===undefined||S.some((x,j)=>Boolean(R[j])!==le(b,x)))throw Error("closure key");keys.push(i);
   }
   // Direct face marginal and its poset zeta transform.
   let w=S.map(()=>rnd(21)-10),marg=A.map(a=>S.reduce((z,x,i)=>z+(F.every((j,k)=>x[j]===a[k])?w[i]:0),0));
   let mom=A.map(a=>A.reduce((z,b,j)=>z+(F.every((i,k)=>axes[i].le(a[k],b[k]))?marg[j]:0),0));
   let zz=zeta(w);
   if(mom.some((v,i)=>v!==(keys[i]<0?0:zz[keys[i]])))throw Error("actual marginal transform");faceChecks+=A.length;
   map.push({rows,keys});
  }
  for(let t=0;t<4;t++){
   let menus=map.filter(()=>rnd(2)),rows=menus.flatMap(x=>x.rows),keys=menus.flatMap(x=>x.keys),vis=new Set(keys.filter(x=>x>=0));
   for(let p of [2,5,7]){if(rank(rows,p)!==vis.size)throw Error("rank");rankChecks++;}
   let zz=S.map(()=>rnd(21)-10),w=inverse(zz);
   if(rows.some((r,i)=>r.reduce((s,x,j)=>s+x*w[j],0)!==(keys[i]<0?0:zz[keys[i]])))throw Error("compatible extension");extensions+=rows.length;
   // invisible basis vectors map to zero exactly, visible basis vectors give grouped unit outputs.
   for(let b=0;b<S.length;b++){let f=S.map((_,i)=>Number(i===b)),v=inverse(f);if(rows.some((r,i)=>r.reduce((s,x,j)=>s+x*v[j],0)!==Number(keys[i]===b)))throw Error("kernel/key basis");}
   menuPanels++;
  }
 }
}
console.log({supports,closed,thresholds,empty,transforms,menuPanels,rankChecks,groupChecks,faceChecks,extensions});
