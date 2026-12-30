// Exact standalone literal topology for sparse-center star, no geometry approximation.
const R=[[3,2,1,3,[0,1,3,2]],[3,1,0,2,[3,2,0,1]],[4,2,5,2,[0,3,2,1]],[1,1,4,3,[0,3,2,1]],[2,3,5,0,[1,2,3,0]],[3,0,0,1,[1,3,0,2]],[0,0,2,2,[2,3,1,0]],[4,1,5,3,[1,3,0,2]],[2,1,5,1,[0,1,3,2]],[2,0,0,3,[3,0,1,2]],[1,2,4,0,[3,2,0,1]],[3,3,1,0,[1,2,3,0]]];
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]], G=[[0,1,5,15,16,17,21,33],[2,9,10,19,23,29],[3,4,6,7,11,12,14,18,20,22,25,26,27,30,31,35],[8,13,24,28,32,34]], VREC=4;
const assert=(p,m)=>{if(!p)throw Error(m)};
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const idx=(a,b)=>E.findIndex(z=>z.includes(a)&&z.includes(b));
class DS{constructor(n){this.p=Array.from({length:n},(_,i)=>i)}get(x){while(this.p[x]!==x){this.p[x]=this.p[this.p[x]];x=this.p[x]}return x}join(x,y){this.p[this.get(x)]=this.get(y)}}
const row=Array(36);G.forEach((g,i)=>g.forEach(x=>row[x]=i));
const baseFaces=new Set();for(const [t,f,u,g,p] of R){assert(!baseFaces.has(4*t+f)&&!baseFaces.has(4*u+g)&&4*t+f!==4*u+g,'face pairing');baseFaces.add(4*t+f);baseFaces.add(4*u+g);assert(p[f]===g&&new Set(p).size===4&&p.reduce((s,x,i)=>s+p.slice(i+1).filter(y=>x>y).length,0)%2===1,'orientation')}
assert(baseFaces.size===24,'all faces');
function build(n){let ed=new DS(36*n),en=new DS(72*n),co=new DS(24*n),adj=Array.from({length:36*n},()=>[]),j=0;
for(let s=0;s<n;s++)for(let k=0;k<R.length;k++){let [t,f,u,g,p]=R[k],T=t+6*s,U=u+6*((s+(k===VREC?1:0))%n);for(let v=0;v<4;v++)if(v!==f)co.join(4*T+v,4*U+p[v]);for(let i=0;i<6;i++){let [a,b]=E[i];if(a===f||b===f)continue;let v=idx(p[a],p[b]),x=6*T+i,y=6*U+v,flip=p[a]!==E[v][0]?1:0;assert(row[x%36]===row[y%36],'label');ed.join(x,y);en.join(2*x,2*y+flip);en.join(2*x+1,2*y+1-flip);adj[x].push([y,j,k,1,flip]);adj[y].push([x,j,k,-1,flip]);j++}}
let O=new Map();for(let i=0;i<36*n;i++){let a=ed.get(i);if(!O.has(a))O.set(a,[]);O.get(a).push(i)};let Q=[...O.values()];assert(Q.every(g=>new Set(g.flatMap(e=>[en.get(2*e),en.get(2*e+1)])).size===2&&new Set(g.map(e=>row[e%36])).size===1),'unreversed');assert(new Set(Array.from({length:24*n},(_,i)=>co.get(i))).size===1,'one vertex link');
for(let g of Q){let x=g[0],prev=-1,w=Array(R.length).fill(0),flip=0,seen=new Set();for(let k=0;k<g.length;k++){let a=adj[x].find(a=>a[1]!==prev);assert(a&&!seen.has(x),'one edge cycle');seen.add(x);w[a[2]]+=a[3];flip^=a[4];x=a[0];prev=a[1]}assert(x===g[0]&&flip===0&&seen.size===g.length,'both endpoint winds same');if(n===1){let z=row[g[0]];assert(eq(g,G[z]),'literal owner');assert(w[VREC]===[-1,0,-1,1][z],'wind')}}
for(let z=0;z<4;z++){let t=Q.filter(g=>row[g[0]%36]===z),count=[1,n,1,1][z],len=[8*n,6,16*n,6*n][z];assert(t.length===count&&t.every(g=>g.length===len),'counts')}
let leaves=Q.filter(g=>[1].includes(row[g[0]%36])),C=Q.find(g=>row[g[0]%36]===3),seen=new Set();for(let l of leaves){let sh=new Set(l.map(e=>Math.floor(e/36))),cells=new Set(l.map(e=>Math.floor(e/6)));assert(sh.size===1&&l.every(e=>adj[e].every(a=>a[2]!==VREC)),'private leaf');assert(C.filter(e=>cells.has(Math.floor(e/6))).length===3,'center cooccur');}
const defect=t=>{let z=row.slice(6*t,6*t+6).map(x=>[1,3].includes(x));assert(z.every((b,i)=>!b||!z[(i+3)%6]),'no opposite');return z.filter(Boolean).length<3||![0,1,2,3].some(v=>E.every((e,i)=>!z[i]||e.includes(v)))}
for(let t=0;t<6;t++)defect(t);for(let g of Q.filter(g=>[1,3].includes(row[g[0]%36])&&g.length===6))assert(g.some(e=>defect(Math.floor((e%36)/6))),'degree6 defect');
assert(2*Q.length-12*n===6-10*n&&2*Q.length-12*n<0,'negative link');return {n,owners:Q.length,leaf:leaves.length,center:C.length,chi:2*Q.length-12*n}}
let all=[];for(let n=1;n<=24;n++)all.push(build(n));console.log('PASS no-opposite defect literal topology',all.length,all[0],all[23]);
