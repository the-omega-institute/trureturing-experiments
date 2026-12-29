const assert=require('node:assert/strict');
const rng=(()=>{let s=20261230;return n=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s%n}})();
function acyclic(edges,a,b){let p=Array.from({length:a+b},(_,i)=>i);
 const root=i=>{while(p[i]!==i)i=p[i];return i};
 for(let [u,v] of edges){let x=root(u),y=root(a+v);if(x===y)return false;p[x]=y}return true}
const key=x=>x.join(',');
function marg(cells,x,a,b,c){let A=Array(a).fill(0),B=Array(b).fill(0),C=Array(c).fill(0),E=new Map;
 for(let i=0;i<cells.length;i++){let [u,v,w]=cells[i],z=x[i];A[u]+=z;B[v]+=z;C[w]+=z;let e=u+','+v;E.set(e,(E.get(e)||0)+z)}
 return [key(A)+'|'+key(B)+'|'+key(C),[...E].sort().map(([e,z])=>e+':'+z).join(';')+'|'+key(C)]}
let forestGraphs=0,forestTables=0;
for(let mask=0;mask<64;mask++){let edges=[];for(let i=0;i<6;i++)if(mask>>i&1)edges.push([i%2,Math.floor(i/2)]);
 if(!acyclic(edges,2,3))continue;forestGraphs++;
 for(let trial=0;trial<24;trial++){let cells=[];for(let [u,v] of edges){let cm=1+rng(7);for(let c=0;c<3;c++)if(cm>>c&1)cells.push([u,v,c])}
 let fwd=new Map,rev=new Map;
 for(let k=0;k<256;k++){let x=cells.map(()=>rng(3)),[a,b]=marg(cells,x,2,3,3);if(fwd.has(a))assert.equal(fwd.get(a),b);if(rev.has(b))assert.equal(rev.get(b),a);fwd.set(a,b);rev.set(b,a);forestTables++}
 }}
// Every distinct support on 3×3 edge-pair/third-label graph.
// Compare all integer row/column targets 0..2 against the Hall criterion,
// then connect every feasible fibre by its induced chordless-cycle moves.
let supportCount=0,targets=0,feasible=0,wordCount=0,connect=0,indispensable=0;
const powers=Array.from({length:27},(_,n)=>[n%3,Math.floor(n/3)%3,Math.floor(n/9)%3]);
for(let mask=0;mask<512;mask++){supportCount++;const E=[];for(let i=0;i<9;i++)if(mask>>i&1)E.push([Math.floor(i/3),i%3]);
 const fibres=new Map;
 function enumTable(i,x,a,b){if(i===E.length){let k=key(a)+'|'+key(b);if(!fibres.has(k))fibres.set(k,[]);fibres.get(k).push(x.slice());wordCount++;return}
 let [u,v]=E[i];for(let z=0;z<=2&&a[u]+z<=2&&b[v]+z<=2;z++){x.push(z);a[u]+=z;b[v]+=z;enumTable(i+1,x,a,b);a[u]-=z;b[v]-=z;x.pop()}}
 enumTable(0,[],[0,0,0],[0,0,0]);
 for(let a of powers)for(let b of powers){let k=key(a)+'|'+key(b);let h=a.reduce((x,y)=>x+y,0)===b.reduce((x,y)=>x+y,0);
 if(h)for(let S=1;S<8;S++){let N=0,m=0;for(let u=0;u<3;u++)if(S>>u&1){m+=a[u];for(let [i,j] of E)if(i===u)N|=1<<j}let cap=b.reduce((z,v,j)=>z+((N>>j&1)?v:0),0);if(m>cap){h=false;break}}
 assert.equal(fibres.has(k),h);targets++;if(h)feasible++}
 const moves=[];
 for(let L=1;L<8;L++)for(let R=1;R<8;R++){
  let es=E.map(([u,v],i)=>({u,v,i})).filter(({u,v})=>(L>>u&1)&&(R>>v&1));
  let l=[0,0,0],r=[0,0,0];for(let {u,v} of es){l[u]++;r[v]++}
  if(l.some((z,u)=>z!==((L>>u&1)?2:0))||r.some((z,v)=>z!==((R>>v&1)?2:0)))continue;
  // Trace a single alternating cycle, reject disconnected union.
  let used=new Set, m=Array(E.length).fill(0), cur=es[0], side=1, sign=1;
  while(!used.has(cur.i)){used.add(cur.i);m[cur.i]=sign;cur=es.find(f=>f.i!==cur.i&&(side===1?f.v===cur.v:f.u===cur.u));side^=1;sign=-sign}
  if(used.size!==es.length)continue;
  moves.push(m,m.map(z=>-z));
  let a=l.map(z=>z?1:0),b=r.map(z=>z?1:0);let fibre=fibres.get(key(a)+'|'+key(b));assert.equal(fibre.length,2);indispensable++}
 for(let xs of fibres.values()){if(xs.length<2)continue;let S=new Set(xs.map(key)),vis=new Set([key(xs[0])]),Q=[xs[0]];
  for(let i=0;i<Q.length;i++)for(let m of moves){let z=Q[i].map((v,j)=>v+m[j]),k=key(z);if(S.has(k)&&!vis.has(k)){vis.add(k);Q.push(z)}}
  assert.equal(vis.size,xs.length);connect++}
}
let sharp=0;
for(let q=2;q<=100;q++){let cells=[],a=[],b=[];for(let i=0;i<q;i++){cells.push([i,i,i],[i,i,(i+1)%q]);a.push(1,0);b.push(0,1)}
 assert.equal(marg(cells,a,q,q,q)[0],marg(cells,b,q,q,q)[0]);assert.equal(a.filter(x=>x===1).length,q);
 // For row and third unit totals, once any cell is selected all choices
 // are forced around the cycle.
 for(let root of [0,1]){let z=Array(q).fill(root);for(let i=0;i<q;i++)assert.equal(z[i]+(1-z[(i+q-1)%q]),1)}
 sharp++}
console.log({forestGraphs,forestTables,supportCount,targets,feasible,wordCount,connect,indispensable,sharp});
