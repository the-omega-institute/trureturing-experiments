const result = (() => {

const I=Array.from({length:16},(_,i)=>+(i%5===0));
const J=[-1,1,1,1];
const roots=[[0,1,-1,0],[1,1,1,1],[1,1,1,-1],[0,1,1,0],[1,1,-1,1],[1,1,-1,-1]];
const poles=[[2,1,1,0],[2,1,-1,0]];
function mat(a,b){return Array.from({length:16},(_,p)=>[0,1,2,3].reduce((x,k)=>x+a[4*(p>>2)+k]*b[4*k+(p&3)],0))}
function vec(a,b){return [0,1,2,3].map(i=>b.reduce((s,x,j)=>s+a[4*i+j]*x,0))}
function ref(n){return I.map((x,p)=>x-n[p>>2]*n[p&3]*J[p&3])}
const gen=roots.map(ref);
function key(a){return a.join(',')}
function mir(a){let p=a.find(x=>x!==0);return key(p<0?a.map(x=>-x):a)}
function adj(Q){let idx=new Map(Q.map((a,i)=>[key(a),i]));return Q.map(a=>gen.map(b=>idx.get(key(mat(a,b)))))}
function bd(Q){let ad=adj(Q),m=new Map();for(let i=0;i<Q.length;i++)for(let j=0;j<6;j++)if(ad[i][j]===undefined){let n=vec(Q[i],roots[j]);m.set(mir(n),n)}return [...m.values()]}
function dbl(Q,r){let t=ref(r);return [...Q,...Q.map(a=>mat(t,a))]}
function check(Q){let a=adj(Q),bad=0;for(let v of a){if(v.slice(0,3).every(x=>x===undefined))bad++;if(v.slice(3).every(x=>x===undefined))bad++}
if(bad)return {bad};
let sq=[],at=Array.from({length:Q.length},()=>[]);for(let v=0;v<a.length;v++)for(let i=0;i<3;i++){let p=a[v][i],q=a[v][i+3];if(p===undefined||q===undefined)continue;let r=a[p][i+3];if(r===undefined||r!==a[q][i])throw Error('not convex square');let z=[v,p,q,r].sort((a,b)=>a-b);if(z[0]!==v)continue;let k=sq.length;sq.push(z);for(let j of z)at[j].push(k)}
let pivot=new Map(),mask=(1n<<BigInt(sq.length))-1n;for(let x of at){let row=(1n<<BigInt(sq.length))|x.reduce((s,i)=>s|(1n<<BigInt(i)),0n);while(row&mask){let p=(row&(-row)).toString();if(!pivot.has(p)){pivot.set(p,row);break}row^=pivot.get(p)}if(!(row&mask)&&row)throw Error('no mod2 solution')}
let sol=0n;let pp=[...pivot.entries()].sort((a,b)=>BigInt(a[0])>BigInt(b[0])?-1:1);for(let [p,r] of pp){let w=r&sol,c=0;while(w){c^=1;w&=w-1n}if(c!==Number((r>>BigInt(sq.length))&1n))sol|=BigInt(p)}
if(at.some(x=>x.filter(i=>sol&(1n<<BigInt(i))).length%2!==1))throw Error('invalid GF2 solution');let trip=at.filter(x=>x.filter(i=>sol&(1n<<BigInt(i))).length===3).length;
return {bad,trip,squares:sq.length,rank:pivot.size,free:sq.length-pivot.size,counts:at.reduce((s,x)=>(s[x.length]=(s[x.length]||0)+1,s),{}),mod:Q.length%4}
}
let seed=1234;function rand(){seed=(seed*1664525+1013904223)>>>0;return seed/4294967296}

// 44 actual chambers; reachability from identity checked via generator adjacency.
let Q=[[1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1],[1,0,0,0,0,0,1,0,0,1,0,0,0,0,0,1],[1,0,0,0,0,0,-1,0,0,-1,0,0,0,0,0,1],[1,0,0,0,0,-1,0,0,0,0,-1,0,0,0,0,1],[2,-1,-1,-1,1,0,-1,-1,1,-1,0,-1,1,-1,-1,0],[2,-1,1,-1,1,0,1,-1,-1,1,0,1,1,-1,1,0],[3,-2,0,-2,2,-1,0,-2,0,0,-1,0,2,-2,0,-1],[2,-1,-1,1,1,0,-1,1,1,-1,0,1,-1,1,1,0],[2,-1,1,1,1,0,1,1,-1,1,0,-1,-1,1,-1,0],[3,-2,0,2,2,-1,0,2,0,0,-1,0,-2,2,0,-1],[2,-1,-1,-1,1,-1,0,-1,1,0,-1,-1,1,-1,-1,0],[2,-1,-1,1,1,-1,0,1,1,0,-1,1,-1,1,1,0],[3,-2,-2,0,2,-1,-2,0,2,-2,-1,0,0,0,0,-1],[2,-1,1,-1,1,-1,0,-1,-1,0,-1,1,1,-1,1,0],[2,-1,1,1,1,-1,0,1,-1,0,-1,-1,-1,1,-1,0],[3,-2,2,0,2,-1,2,0,-2,2,-1,0,0,0,0,-1],[3,-2,2,0,2,-2,1,0,-2,1,-2,0,0,0,0,-1],[3,-2,-2,0,2,-2,-1,0,2,-1,-2,0,0,0,0,-1],[2,1,-1,1,1,0,-1,1,-1,-1,0,-1,-1,-1,1,0],[2,1,-1,1,1,1,0,1,-1,0,1,-1,-1,-1,1,0],[3,0,-2,2,2,0,-1,2,0,-1,0,0,-2,0,2,-1],[5,-4,2,2,2,-2,1,0,4,-3,2,2,2,-2,0,1],[6,-5,1,3,3,-3,0,1,5,-4,1,3,1,-1,1,0],[3,2,0,2,2,1,0,2,0,0,1,0,-2,-2,0,-1],[3,0,2,2,2,0,1,2,0,1,0,0,-2,0,-2,-1],[2,1,1,1,1,1,0,1,1,0,1,1,-1,-1,-1,0],[2,1,1,1,1,0,1,1,1,1,0,1,-1,-1,-1,0],[5,-4,-2,2,2,-2,-1,0,-4,3,2,-2,2,-2,0,1],[6,-5,-1,3,3,-3,0,1,-5,4,1,-3,1,-1,-1,0],[6,-5,-1,-3,5,-4,-1,-3,-3,3,0,1,-1,1,1,0],[5,-4,-2,-2,4,-3,-2,-2,-2,2,1,0,-2,2,0,1],[5,-2,-4,-2,4,-2,-3,-2,-2,1,2,0,-2,0,2,1],[6,-5,-3,-1,5,-4,-3,-1,-1,1,0,1,-3,3,1,0],[6,-3,-5,-1,5,-3,-4,-1,-1,0,1,1,-3,1,3,0],[9,-8,0,-4,8,-7,0,-4,0,0,1,0,-4,4,0,1],[6,-5,3,-1,5,-4,3,-1,1,-1,0,-1,-3,3,-1,0],[6,-3,5,-1,5,-3,4,-1,1,0,1,-1,-3,1,-3,0],[5,-4,2,-2,4,-3,2,-2,2,-2,1,0,-2,2,0,1],[6,-5,1,-3,5,-4,1,-3,3,-3,0,-1,-1,1,-1,0],[5,-2,4,-2,4,-2,3,-2,2,-1,2,0,-2,0,-2,1],[15,-12,4,8,12,-10,3,6,-4,3,-2,-2,-8,6,-2,-5],[14,-11,5,7,11,-9,4,5,-5,4,-1,-3,-7,5,-3,-4],[15,-12,-4,8,12,-10,-3,6,4,-3,-2,2,-8,6,2,-5],[14,-11,-5,7,11,-9,-4,5,5,-4,-1,3,-7,5,3,-4]];
const ad=adj(Q),idx=new Set(Q.map(key));if(idx.size!==44||key(Q[0])!==key(I))throw Error('bad carrier');
let seen=new Set([0]),todo=[0];while(todo.length){let i=todo.pop();for(let j of ad[i])if(j!==undefined&&!seen.has(j)){seen.add(j);todo.push(j)}}if(seen.size!==44)throw Error('non-generated chamber');
function side(a,r){let p=vec(a,[10,3,0,0]);let d=p.reduce((s,x,i)=>s+BigInt(x)*BigInt(r[i])*(i===0?-1n:1n),0n);return d<0n?-1:d>0n?1:0}
let walls=new Map();for(let i=0;i<Q.length;i++)for(let j=0;j<6;j++)if(ad[i][j]===undefined){let r=vec(Q[i],roots[j]),ss=side(Q[i],r);if(!ss||Q.some(a=>side(a,r)!==ss))throw Error('not supporting');walls.set(mir(r),{r,ss})}
if(walls.size!==32)throw Error('bad wall count');
const aligned=check(Q);if(Q.length!==44||aligned.bad||aligned.trip!==4||aligned.free!==0)throw Error('aligned obstruction failed');
function gcd(a,b){return b?gcd(b,a%b):a}function prim(v){let g=v.reduce((s,x)=>gcd(s,Math.abs(x)),0);return v.map(x=>x/g)}
const pts=new Map();for(let a of Q)for(let v of [[1,1,0,0],[1,0,0,1],[1,0,0,-1]]){let u=prim(vec(a,v));pts.set(key(u),u)}
const V=[...pts.values()],D=V.map(u=>V.map(v=>u[0]*v[0]-u.slice(1).reduce((s,x,i)=>s+x*v[i+1],0)));if(V.length!==30)throw Error('wrong ideal point count');
let o=new Map();for(let u=0;u<V.length;u++)for(let v=u+1;v<V.length;v++){let G=new Map();for(let w=0;w<V.length;w++)if(w!==u&&w!==v){let a=D[u][w],b=D[v][w],g=gcd(a,b),k=`${a/g}/${b/g}`;if(!G.has(k))G.set(k,[]);G.get(k).push(w)}
for(let g of G.values())if(g.length>=4){let rel=(x,y)=>D[x][y]*D[u][v]===2*D[u][x]*D[v][y]?1:D[x][y]*D[u][v]===4*D[u][x]*D[v][y]?2:0;for(let a=0;a<g.length;a++)for(let b=a+1;b<g.length;b++)if(rel(g[a],g[b])===2)for(let c=0;c<g.length;c++)if(c!==a&&c!==b&&rel(g[a],g[c])===1&&rel(g[b],g[c])===1)for(let d=c+1;d<g.length;d++)if(d!==a&&d!==b&&rel(g[c],g[d])===2&&rel(g[a],g[d])===1&&rel(g[b],g[d])===1){let z=[u,v,g[a],g[b],g[c],g[d]].sort((a,b)=>a-b);o.set(z.join(','),{z,pairs:[[u,v],[g[a],g[b]],[g[c],g[d]]]})}}}
const O=[...o.values()];if(O.length!==27)throw Error('candidate count');
const det=(a,b,c)=>a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
const dot=(a,b)=>a.reduce((s,x,i)=>s+BigInt(x)*BigInt(b[i]),0n);
const norm=(a,b,c)=>[0,1,2,3].map(i=>(i%2?-1:1)*det(...[a,b,c].map(x=>x.filter((_,j)=>j!==i))));
const normals=O.map(({pairs,z})=>{let ns=[];for(let a of pairs[0])for(let b of pairs[1])for(let c of pairs[2]){let n=norm(V[a],V[b],V[c]);let v=z.find(x=>x!==a&&x!==b&&x!==c);if(dot(n,V[v])<0n)n=n.map(x=>-x);if(z.some(x=>dot(n,V[x])<0n))throw Error('not face');ns.push(n)}return ns});

const samples=[[100,35,5,2],[100,-5,-44,5],[156,100,-51,61]];
let rows=samples.map(p=>{if(p[0]<=0||p[0]*p[0]<=p.slice(1).reduce((s,x)=>s+x*x,0))throw Error('not timelike');for(let {r,ss} of walls.values()){let d=p.reduce((s,x,i)=>s+BigInt(x)*BigInt(r[i])*(i===0?-1n:1n),0n);if((d<0n?-1:d>0n?1:0)!==ss)throw Error('sample outside');}if(normals.some(ns=>ns.some(n=>!dot(n,p))))throw Error('sample on candidate plane');return normals.map((ns,j)=>ns.every(n=>dot(n,p)>0n)?j:-1).filter(j=>j>=0)});
if(rows[1].length!==1||rows[2].length!==1||rows[1][0]===rows[2][0]||!rows[0].includes(rows[1][0])||!rows[0].includes(rows[2][0]))throw Error('no contradiction');
return {chambers:Q.length,walls:walls.size,connected:seen.size,aligned,vertices:V.length,candidates:O.length,samples,rows,forcedOctahedra:[O[rows[1][0]],O[rows[2][0]]]};

// Output: {"chambers":44,"walls":32,"connected":44,"aligned":{"bad":0,"trip":4,"squares":13,"rank":13,"free":0,"counts":{"1":40,"3":4},"mod":0},"vertices":30,"candidates":27,"samples":[[100,35,5,2],[100,-5,-44,5],[156,100,-51,61]],"rows":[[0,1,2,3,8,10,19],[10],[0]],"forcedOctahedra":[{"z":[0,1,2,3,4,5],"pairs":[[3,4],[1,2],[0,5]]},{"z":[0,1,2,6,7,8],"pairs":[[6,7],[2,8],[0,1]]}]}
})();
console.log(JSON.stringify(result));
