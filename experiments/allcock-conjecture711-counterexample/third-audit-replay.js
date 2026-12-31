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

let wallMargins=Array(Q.length).fill(0), samples=[[100,35,5,2],[100,-5,-44,5],[156,100,-51,61]];
let polesChecked=0,allVertices=0,strictMargins=[];
function d(u,v){return u[0]*v[0]-u.slice(1).reduce((x,y,i)=>x+y*v[i+1],0)}
for(let g of Q){
 let col=[0,1,2,3].map(i=>[0,1,2,3].map(j=>g[4*j+i]));
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(d(col[i],col[j])!==(i===j?(i===0?1:-1):0))throw Error("Lorentz");
 if(g[0]<=0)throw Error("future");
 for(let v of [[1,1,0,0],[1,0,0,1],[1,0,0,-1],...poles]){
   let p=vec(g,v);
   for(let {r,ss} of walls.values())if(-ss*d(p,r)<0)throw Error("vertex outside wall");
   allVertices++;
 }
 for(let [k,p] of poles.entries()){
  let i=idx.has(key(mat(g,gen[3*k])))?3*k:[3*k+1,3*k+2].find(i=>idx.has(key(mat(g,gen[i]))));
  if(i===undefined||d(p,roots[i])!==0)throw Error("pole incidence");
  let h=mat(g,gen[i]); let midpoint=vec(g,p),gTest=vec(g,[10,3,0,0]);
  // Actual pole lies in a nontrivial common edge after gluing; choose opposite tangent across reflection mirror within the compact face sector.
  if(key(vec(h,p))!==key(midpoint))throw Error("pole not fixed");
  polesChecked++;
 }
}
for(let p of samples){let ms=[...walls.values()].map(({r,ss})=>-ss*d(p,r)); if(Math.min(...ms)<=0)throw Error("outside");strictMargins.push({norm:d(p,p),min:Math.min(...ms)})}
let all=new Map(),comb=0,matchingCount=0;
function test(z){
 comb++;
 const u=z[0];
 for(let vi=1;vi<6;vi++){
  const v=z[vi],w=z.filter(x=>x!==u&&x!==v);
  if(w.some(x=>D[u][x]*D[v][w[0]]!==D[v][x]*D[u][w[0]]))continue;
  for(let m=1;m<4;m++){
    matchingCount++;let [a,b]=[w[0],w[m]], [c,e]=w.filter(x=>x!==a&&x!==b), pairs=[[a,b],[c,e]];
    let good=true;
    for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
       let f=pairs.some(([x,y])=>(x===w[i]&&y===w[j])||(x===w[j]&&y===w[i]))?4:2;
       if(D[w[i]][w[j]]*D[u][v]!==f*D[u][w[i]]*D[v][w[j]])good=false;
    }
    if(good)all.set(key(z),{z,pairs:[[u,v],...pairs]});
  }
 }
}
function subsets(z,start){if(z.length===6){test(z);return}for(let i=start;i<=V.length-6+z.length;i++)subsets([...z,i],i+1)}
subsets([],0);
if(comb!==593775||all.size!==27)throw Error("brute force");
return {allVertices,polesChecked,strictMargins,comb,matchingCount,candidates:[...all.keys()]};
})();
console.log(JSON.stringify(result));
