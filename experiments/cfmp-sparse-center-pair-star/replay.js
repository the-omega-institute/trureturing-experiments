// Exact standalone literal topology for sparse-center star, no geometry approximation.
const R=[[2,1,6,2,[3,2,0,1]],[5,1,5,3,[2,3,1,0]],[6,3,4,1,[2,0,3,1]],[6,1,0,3,[1,3,0,2]],[6,0,5,2,[2,1,0,3]],[0,0,4,2,[2,3,1,0]],[2,0,1,3,[3,0,1,2]],[1,0,3,3,[3,0,1,2]],[5,0,0,2,[2,1,0,3]],[1,2,4,3,[2,0,3,1]],[2,2,1,1,[0,2,1,3]],[4,0,0,1,[1,3,0,2]],[3,1,2,3,[0,3,2,1]],[3,2,3,0,[1,3,0,2]]];
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]], G=[[0,1,27,31,32,35,37,39],[2,4,8,14,26,29,30,33,34,40,41],[3,5,10,13,19,24,28,38],[6,11,15,17,18,21,22,25,36],[7,9,12,16,20,23]], VREC=0;
const assert=(p,m)=>{if(!p)throw Error(m)};
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const idx=(a,b)=>E.findIndex(z=>z.includes(a)&&z.includes(b));
class DS{constructor(n){this.p=Array.from({length:n},(_,i)=>i)}get(x){while(this.p[x]!==x){this.p[x]=this.p[this.p[x]];x=this.p[x]}return x}join(x,y){this.p[this.get(x)]=this.get(y)}}
const row=Array(42);G.forEach((g,i)=>g.forEach(x=>row[x]=i));
const baseFaces=new Set();for(const [t,f,u,g,p] of R){assert(!baseFaces.has(4*t+f)&&!baseFaces.has(4*u+g)&&4*t+f!==4*u+g,'face pairing');baseFaces.add(4*t+f);baseFaces.add(4*u+g);assert(p[f]===g&&new Set(p).size===4&&p.reduce((s,x,i)=>s+p.slice(i+1).filter(y=>x>y).length,0)%2===1,'orientation')}
assert(baseFaces.size===28,'all faces');
function build(n){let ed=new DS(42*n),en=new DS(84*n),co=new DS(28*n),adj=Array.from({length:42*n},()=>[]),j=0;
for(let s=0;s<n;s++)for(let k=0;k<R.length;k++){let [t,f,u,g,p]=R[k],T=t+7*s,U=u+7*((s+(k===VREC?1:0))%n);for(let v=0;v<4;v++)if(v!==f)co.join(4*T+v,4*U+p[v]);for(let i=0;i<6;i++){let [a,b]=E[i];if(a===f||b===f)continue;let v=idx(p[a],p[b]),x=6*T+i,y=6*U+v,flip=p[a]!==E[v][0]?1:0;assert(row[x%42]===row[y%42],'label');ed.join(x,y);en.join(2*x,2*y+flip);en.join(2*x+1,2*y+1-flip);adj[x].push([y,j,k,1,flip]);adj[y].push([x,j,k,-1,flip]);j++}}
let O=new Map();for(let i=0;i<42*n;i++){let a=ed.get(i);if(!O.has(a))O.set(a,[]);O.get(a).push(i)};let Q=[...O.values()];assert(Q.every(g=>new Set(g.flatMap(e=>[en.get(2*e),en.get(2*e+1)])).size===2&&new Set(g.map(e=>row[e%42])).size===1),'unreversed');assert(new Set(Array.from({length:28*n},(_,i)=>co.get(i))).size===1,'one vertex link');
for(let g of Q){let x=g[0],prev=-1,w=Array(R.length).fill(0),flip=0,seen=new Set();for(let k=0;k<g.length;k++){let a=adj[x].find(a=>a[1]!==prev);assert(a&&!seen.has(x),'one edge cycle');seen.add(x);w[a[2]]+=a[3];flip^=a[4];x=a[0];prev=a[1]}assert(x===g[0]&&flip===0&&seen.size===g.length,'both endpoint winds same');if(n===1){let z=row[g[0]];assert(eq(g,G[z]),'literal owner');assert(w[VREC]===[0,-1,1,1,0][z],'wind')}}
for(let z=0;z<5;z++){let t=Q.filter(g=>row[g[0]%42]===z),count=[n,1,1,1,n][z],len=[8,11*n,8*n,9*n,6][z];assert(t.length===count&&t.every(g=>g.length===len),'counts')}
let leaves=Q.filter(g=>[0,4].includes(row[g[0]%42])),C=Q.find(g=>row[g[0]%42]===2),seen=new Set();for(let l of leaves){let cells=new Set(l.map(e=>Math.floor(e/6)));assert([...cells].every(x=>!seen.has(x)),'no leaf pair');cells.forEach(x=>seen.add(x));let ct=C.filter(x=>cells.has(Math.floor(x/6))).length;assert(ct===(row[l[0]%42]===0?5:3),'sparse count')}
assert(C.length<6*leaves.length,'outside earlier block class');assert(2*Q.length-14*n===6-10*n&&2*Q.length-14*n<0,'negative link');return {n,owners:Q.length,leaf:leaves.length,center:C.length,chi:2*Q.length-14*n}}
let all=[];for(let n=1;n<=24;n++)all.push(build(n));console.log('PASS sparse-center literal topology',all.length,all[0],all[23]);
