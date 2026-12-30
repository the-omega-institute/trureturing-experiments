// Exact standalone literal topology for sparse-center star, no geometry approximation.
const R=[[1,1,5,0,[3,0,1,2]],[3,0,2,3,[3,1,2,0]],[4,1,1,0,[2,0,3,1]],[0,1,2,1,[2,1,0,3]],[0,3,4,0,[3,1,2,0]],[4,3,3,3,[0,2,1,3]],[2,2,1,2,[1,0,2,3]],[0,2,4,2,[1,0,2,3]],[3,2,5,2,[1,0,2,3]],[3,1,5,1,[2,1,0,3]],[1,3,2,0,[1,2,3,0]],[0,0,5,3,[3,0,1,2]]];
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]], G=[[0,2,4,11,15,19,24,26,28,31],[1,3,5,6,9,10,12,13,14,17,18,21,22,23,25,27,29,30,32,35],[7,8,16,20,33,34]], VREC=[1,2];
const assert=(p,m)=>{if(!p)throw Error(m)};
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const idx=(a,b)=>E.findIndex(z=>z.includes(a)&&z.includes(b));
class DS{constructor(n){this.p=Array.from({length:n},(_,i)=>i)}get(x){while(this.p[x]!==x){this.p[x]=this.p[this.p[x]];x=this.p[x]}return x}join(x,y){this.p[this.get(x)]=this.get(y)}}
const row=Array(36);G.forEach((g,i)=>g.forEach(x=>row[x]=i));
const baseFaces=new Set();for(const [t,f,u,g,p] of R){assert(!baseFaces.has(4*t+f)&&!baseFaces.has(4*u+g)&&4*t+f!==4*u+g,'face pairing');baseFaces.add(4*t+f);baseFaces.add(4*u+g);assert(p[f]===g&&new Set(p).size===4&&p.reduce((s,x,i)=>s+p.slice(i+1).filter(y=>x>y).length,0)%2===1,'orientation')}
assert(baseFaces.size===24,'all faces');
function build(n){let ed=new DS(36*n),en=new DS(72*n),co=new DS(24*n),adj=Array.from({length:36*n},()=>[]),j=0;
for(let s=0;s<n;s++)for(let k=0;k<R.length;k++){let [t,f,u,g,p]=R[k],T=t+6*s,U=u+6*((s+(VREC.includes(k)?1:0))%n);for(let v=0;v<4;v++)if(v!==f)co.join(4*T+v,4*U+p[v]);for(let i=0;i<6;i++){let [a,b]=E[i];if(a===f||b===f)continue;let v=idx(p[a],p[b]),x=6*T+i,y=6*U+v,flip=p[a]!==E[v][0]?1:0;assert(row[x%36]===row[y%36],'label');ed.join(x,y);en.join(2*x,2*y+flip);en.join(2*x+1,2*y+1-flip);adj[x].push([y,j,k,1,flip]);adj[y].push([x,j,k,-1,flip]);j++}}
let O=new Map();for(let i=0;i<36*n;i++){let a=ed.get(i);if(!O.has(a))O.set(a,[]);O.get(a).push(i)};let Q=[...O.values()];assert(Q.every(g=>new Set(g.flatMap(e=>[en.get(2*e),en.get(2*e+1)])).size===2&&new Set(g.map(e=>row[e%36])).size===1),'unreversed');assert(new Set(Array.from({length:24*n},(_,i)=>co.get(i))).size===1,'one vertex link');
for(let g of Q){let x=g[0],prev=-1,w=Array(R.length).fill(0),flip=0,seen=new Set();for(let k=0;k<g.length;k++){let a=adj[x].find(a=>a[1]!==prev);assert(a&&!seen.has(x),'one edge cycle');seen.add(x);w[a[2]]+=a[3];flip^=a[4];x=a[0];prev=a[1]}assert(x===g[0]&&flip===0&&seen.size===g.length,'both endpoint winds same');if(n===1){let z=row[g[0]];assert(eq(g,G[z]),'literal owner');assert(w[1]+w[2]===[-1,-1,0][z],'wind')}}
for(let z=0;z<3;z++){let t=Q.filter(g=>row[g[0]%36]===z),count=[1,1,n][z],len=[10*n,20*n,6][z];assert(t.length===count&&t.every(g=>g.length===len),'counts')}
let leaves=Q.filter(g=>[2].includes(row[g[0]%36])),C=Q.find(g=>row[g[0]%36]===0),seen=new Set();for(let l of leaves){let sheets=new Set(l.map(e=>Math.floor(e/36))),cells=new Set(l.map(e=>Math.floor(e/6)));assert(sheets.size===1,'leaf private sheet');assert(l.every(e=>adj[e].every(a=>!VREC.includes(a[2]))),'leaf no shifted crossings');let sh=[...sheets][0];assert(C.filter(e=>Math.floor(e/36)===sh).length===10,'center ten per block');assert(C.filter(e=>cells.has(Math.floor(e/6))).length===4,'co-occurs four')}
for(let t=0;t<6;t++){let L=row.slice(6*t,6*t+6);assert(L.some(z=>z!==1),'no all-high');for(let i=0;i<6;i++)if(L[i]===1)assert(L.some((z,j)=>z!==1&&j!==(i+3)%6),'no opposite-guarded high')}
assert(2*Q.length-12*n===4-10*n&&2*Q.length-12*n<0,'negative link');return {n,owners:Q.length,leaf:leaves.length,center:C.length,chi:2*Q.length-12*n}}
let all=[];for(let n=1;n<=24;n++)all.push(build(n));console.log('PASS overlapping reoptimized no-guard literal topology',all.length,all[0],all[23]);
