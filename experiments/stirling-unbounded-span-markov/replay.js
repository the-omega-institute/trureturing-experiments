'use strict';
const assert=(ok,msg)=>{if(!ok)throw Error(msg||'check');};
const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
const seq=(a,b)=>Array.from({length:Math.max(0,a-b+1)},(_,i)=>a-i);
const dbl=(a,b)=>seq(a,b).flatMap(x=>[x,x]);
function seed(m){let L=dbl(m,1),H=dbl(3*m,2*m+1),M=dbl(2*m,m+1),E=Array.from({length:m},(_,i)=>[0,2*i+1]).flat(),T=Array.from({length:m},(_,i)=>[2*m+1+3*i,2*m+2+3*i]).flat();return {A:[...H,...L,...M],B:[...L,...H,...M],Z:[...dbl(m+1,2),...dbl(3*m,2*m+2),1,2*m+1],D:[...E,...E,...T]};}
function step(st,p,n){let {used,stack,occ}=st,top=stack.at(-1)||0;let open=p>top&&!(used&(1n<<BigInt(p))),close=p===top&&p>0;if(!(p>=1&&p<=n&&(open||close)))return null;let s=p;while(occ.has(s))s++;let nextOcc=new Set(occ);nextOcc.add(s);return {used:used|(1n<<BigInt(p)),stack:open?[...stack,p]:stack.slice(0,-1),occ:nextOcc,d:s-p};}
const start=()=>({used:0n,stack:[],occ:new Set(),d:-1});
function key(st,t){return t+"|"+st.used+"|"+st.stack.join(",")+"|"+[...st.occ].sort((a,b)=>a-b).join(",");}
function walk(w,n){let st=start(),states=[st],D=[];for(let p of w){st=step(st,p,n);assert(st,"invalid Stirling");states.push(st);D.push(st.d);}return {states,D};}
function exact(n,D,m){let out=[],prefix=[],nodes=0,w=[];function rec(st){nodes++;if(w.length===4*m)prefix.push({w:[...w],st});if(w.length===D.length){assert(st.stack.length===0);out.push([...w]);return;}for(let p=1;p<=n;p++){let t=step(st,p,n);if(!t||t.d!==D[w.length])continue;w.push(p);rec(t);w.pop();}}rec(start());return {out,prefix,nodes};}
function allWords(n,visit){let w=[];function rec(k){if(k>n){visit(w);return;}let old=w;for(let i=0;i<=old.length;i++){w=[...old.slice(0,i),k,k,...old.slice(i)];rec(k+1);}w=old;}rec(1);}
function rawMoves(w){const labels=[...new Set(w)], intervals=labels.map(x=>[w.indexOf(x),w.lastIndexOf(x)+1]);const out=[];
 for(let i=0;i<labels.length;i++)for(let j=i+1;j<labels.length;j++){let a=labels[i],b=labels[j];out.push(w.map(x=>x===a?b:x===b?a:x));}
 for(const [a,b] of intervals){const block=w.slice(a,b),rest=[...w.slice(0,a),...w.slice(b)];for(let z=0;z<=rest.length;z++)out.push([...rest.slice(0,z),...block,...rest.slice(z)]);}
 for(let i=0;i<intervals.length;i++)for(let j=0;j<i;j++){let [a,b]=intervals[i],[c,d]=intervals[j];if(c<a){[a,b,c,d]=[c,d,a,b];}if(b<=c)out.push([...w.slice(0,a),...w.slice(c,d),...w.slice(b,c),...w.slice(a,b),...w.slice(d)]);}
 return out;
}
function arc(st,next,t,p){return [key(st,t),key(next,t+1),p,next.d].join("#");}
let rows=[],allWordsChecked=0,nodeTotal=0,raw=0,windows=0,arcTests=0,vertices=0,cycleRows=0;
for(let m=2;m<=16;m++){
 let n=3*m,{A,B,Z,D}=seed(m),a=walk(A,n),b=walk(B,n),z=walk(Z,n);assert(eq(a.D,D)&&eq(b.D,D),"literal readout "+m);assert(eq(z.D,D.slice(0,4*m)),"defect prefix");
 const f=exact(n,D,m);nodeTotal+=f.nodes;assert(f.out.length===2&&f.out.some(x=>eq(x,A))&&f.out.some(x=>eq(x,B)),"full fibre "+m);
 assert(f.prefix.length===3&&[A.slice(0,4*m),B.slice(0,4*m),Z].every(x=>f.prefix.some(y=>eq(x,y.w))),"prefix inverse "+m);
 for(const p of f.prefix){assert(eq([...p.st.occ].sort((a,b)=>a-b),seq(4*m,1).reverse()));if(eq(p.w,Z))assert(eq(p.st.stack,[1,2*m+1]));else assert(p.st.stack.length===0);}
 if(m===2){let f=[];allWords(n,w=>{allWordsChecked++;if(eq(walk(w,n).D,D))f.push([...w]);});assert(f.length===2&&f.some(w=>eq(w,A))&&f.some(w=>eq(w,B)));}
 for(let [x,y] of [[A,B],[B,A]]){for(let w of rawMoves(x)){raw++;assert(!eq(w,y),"natural edge");}let min=Infinity;for(let i=0;i<x.length;i++)for(let j=i+1;j<=x.length;j++){let w=[...x.slice(0,i),...y.slice(i,j),...x.slice(j)];if(eq(w,y)){let p=x.slice(i,j).sort((a,b)=>a-b),q=y.slice(i,j).sort((a,b)=>a-b);assert(eq(p,q));windows++;min=Math.min(min,j-i);}}assert(min===4*m);}
 let arcs=new Map(),diff=new Map(),cycleVertices=new Set();for(let t=0;t<A.length;t++){for(let [w,s,sgn] of [[A,a.states,1],[B,b.states,-1]]){let e=arc(s[t],s[t+1],t,w[t]);arcs.set(e,[key(s[t],t),key(s[t+1],t+1),t,D[t]]);diff.set(e,(diff.get(e)||0)+sgn);}if(t>0&&t<4*m)assert(key(a.states[t],t)!==key(b.states[t],t),"early common state");if(t>=4*m)assert(key(a.states[t],t)===key(b.states[t],t),"unmerged suffix");}
 let nz=[...diff].filter(([e,c])=>c),balance=new Map(),readout=new Map(),pos=0,neg=0;
 for(let [e,c] of nz){let [x,y,t,d]=arcs.get(e);cycleVertices.add(x);cycleVertices.add(y);balance.set(x,(balance.get(x)||0)+c);balance.set(y,(balance.get(y)||0)-c);readout.set(t+"#"+d,(readout.get(t+"#"+d)||0)+c);if(c>0)pos+=c;else neg-=c;}
 assert(nz.length===8*m&&cycleVertices.size===8*m&&pos===4*m&&neg===4*m&&[...balance.values(),...readout.values()].every(c=>c===0),"primitive circuit supports");
 vertices+=cycleVertices.size;cycleRows+=nz.length;
 // Check every potential transition between the induced, observed prefix-cycle vertices.
 let potential=new Set();for(let t=0;t<4*m;t++){let sources=[a.states[t],b.states[t]],targets=new Set([key(a.states[t+1],t+1),key(b.states[t+1],t+1)]);for(let s of sources)for(let p=1;p<=n;p++){arcTests++;let q=step(s,p,n);if(q&&q.d===D[t]&&targets.has(key(q,t+1)))potential.add(arc(s,q,t,p));}}
 assert(potential.size===8*m&&[...potential].every(e=>diff.get(e)===1||diff.get(e)===-1),"no observed chord or alternate arc");
 rows.push({m,n,fibre:f.out.length,prefix:f.prefix.length,nodes:f.nodes,span:4*m,circuitDegree:pos});
}
console.log(JSON.stringify({status:"PASS",rows,allWordsChecked,nodeTotal,raw,windows,arcTests,vertices,cycleRows}));
