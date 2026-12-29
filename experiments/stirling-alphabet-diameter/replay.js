'use strict';
const assert=(b,msg)=>{if(!b)throw new Error(msg||'assertion');};
const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
const upto=(a,b)=>Array.from({length:Math.max(0,b-a+1)},(_,i)=>a+i);
function park(w){const occ=new Set(),spots=[],D=[];for(const p of w){let s=p;while(occ.has(s))s++;occ.add(s);spots.push(s);D.push(s-p);}return {spots,D};}
function seeds(n){const c=upto(4,n-1),suffix=[...c,...[...c].reverse(),3,1];return {A:[1,2,2,3,n,n,...suffix],B:[2,n,n,2,1,3,...suffix],D:[0,0,1,1,0,...Array(n-4).fill(1),3,...upto(2,n-2).map(x=>2*x),2*n-1]};}
function stackFibre(n,D){
  let out=[],vis=0,depth=Array(2*n+1).fill(0),w=[],st=[],used=new Set(),occ=new Set();
  function rec(){vis++;depth[w.length]++;if(w.length===2*n){out.push([...w]);return;}
    const top=st.at(-1)||0, opts=[];if(top)opts.push([top,false]);for(let p=top+1;p<=n;p++)if(!used.has(p))opts.push([p,true]);
    for(const [p,open] of opts){let s=p;while(occ.has(s))s++;if(s-p!==D[w.length])continue;
      w.push(p);occ.add(s);if(open){st.push(p);used.add(p);}else st.pop();
      rec();if(open){st.pop();used.delete(p);}else st.push(p);occ.delete(s);w.pop();
    }
  }rec();return {out,vis,depth};
}
function allWords(n,visit){let w=[];function rec(k){if(k>n){visit(w);return;}const old=w;for(let i=0;i<=old.length;i++){w=[...old.slice(0,i),k,k,...old.slice(i)];rec(k+1);}w=old;}rec(1);}
function rawMoves(w){const labels=[...new Set(w)], intervals=labels.map(x=>[w.indexOf(x),w.lastIndexOf(x)+1]);const out=[];
 for(let i=0;i<labels.length;i++)for(let j=i+1;j<labels.length;j++){let a=labels[i],b=labels[j];out.push(w.map(x=>x===a?b:x===b?a:x));}
 for(const [a,b] of intervals){const block=w.slice(a,b),rest=[...w.slice(0,a),...w.slice(b)];for(let z=0;z<=rest.length;z++)out.push([...rest.slice(0,z),...block,...rest.slice(z)]);}
 for(let i=0;i<intervals.length;i++)for(let j=0;j<i;j++){let [a,b]=intervals[i],[c,d]=intervals[j];if(c<a){[a,b,c,d]=[c,d,a,b];}if(b<=c)out.push([...w.slice(0,a),...w.slice(c,d),...w.slice(b,c),...w.slice(a,b),...w.slice(d)]);}
 return out;
}
let allChecked=0,rawChecked=0,diameterChecked=0,stackNodes=0,rows=[];
for(let n=5;n<=17;n++){
 const {A,B,D}=seeds(n),a=park(A),b=park(B);assert(eq(a.D,D)&&eq(b.D,D),"literal D "+n);
 for(const spots of [a.spots,b.spots]){assert(eq([...spots.slice(0,n+1)].sort((x,y)=>x-y),upto(1,n+1)));assert(eq(spots.slice(n+1),upto(n+2,2*n)));}
 const {out,vis}=stackFibre(n,D);stackNodes+=vis;assert(out.length===2&&out.some(x=>eq(x,A))&&out.some(x=>eq(x,B)),"stack fibre "+n);
 if(n<=7){let total=0,f=[];allWords(n,w=>{total++;if(eq(park(w).D,D))f.push([...w]);});allChecked+=total;assert(f.length===2&&f.some(x=>eq(x,A))&&f.some(x=>eq(x,B)),"literal insertion "+n);}
 for(const [x,y] of [[A,B],[B,A]]){for(const z of rawMoves(x)){rawChecked++;assert(!eq(z,y),"raw move");}
  let possible=0,min=Infinity;for(let i=0;i<x.length;i++)for(let j=i+1;j<=x.length;j++){
   const z=[...x.slice(0,i),...y.slice(i,j),...x.slice(j)];if(!eq(z,y))continue;
   let before=x.slice(i,j),after=y.slice(i,j);assert(eq([...before].sort((a,b)=>a-b),[...after].sort((a,b)=>a-b)));
   const dia=Math.max(...before)-Math.min(...before);diameterChecked++;possible++;min=Math.min(min,dia);
  }assert(min===n-1&&possible>0,"diameter");
 }
 rows.push({n,nodes:vis,fibre:2,minimumDiameter:n-1});
}
console.log(JSON.stringify({status:"PASS",rows,allChecked,rawChecked,diameterChecked,stackNodes}));
