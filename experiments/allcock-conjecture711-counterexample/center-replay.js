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

const R=[...walls.values()].map(({r,ss})=>r.map(x=>BigInt(ss>0?-x:x))),N=R.map(r=>r.map((x,i)=>i===0?-x:x));
const rawdot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),D2=(u,v)=>u[0]*v[0]-u.slice(1).reduce((s,x,i)=>s+x*v[i+1],0n);
const gcdB=(a,b)=>b?gcdB(b,a%b):a,primB=v=>{let g=v.reduce((s,x)=>gcdB(s,x<0n?-x:x),0n);return v.map(x=>x/g)};
const det=(a,b,c)=>a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
const cross=(a,b,c)=>[0,1,2,3].map(i=>(i%2?-1n:1n)*det(...[a,b,c].map(x=>x.filter((_,j)=>j!==i))));
let VV=new Map(),checks=0;for(let i=0;i<N.length;i++)for(let j=i+1;j<N.length;j++)for(let k=j+1;k<N.length;k++){checks++;let w=cross(N[i],N[j],N[k]);if(!w[0])continue;if(w[0]<0n)w=w.map(x=>-x);if(N.some(n=>rawdot(n,w)>0n))continue;if(D2(w,w)!==0n)throw Error('nonideal vertex');w=primB(w);VV.set(key(w),w)}
const orig=V.map(key);if(VV.size!==orig.length||[...VV.keys()].some(k=>!orig.includes(k)))throw Error('vertex mismatch');
let edges=0,vv=[...VV.values()];for(let i=0;i<N.length;i++)for(let j=i+1;j<N.length;j++){let common=vv.filter(x=>rawdot(N[i],x)===0n&&rawdot(N[j],x)===0n);if(common.length>=2){edges++;if(rawdot(R[i],N[j])!==0n)throw Error('nonright edge')}}
if(VV.size!==30||N.length!==32||edges!==60)throw Error('f-vector');
const U=V.map(v=>v.map(BigInt)),id=new Map(U.map((v,i)=>[key(v),i]));let centers=new Map();
for(let i=0;i<U.length;i++)for(let j=i+1;j<U.length;j++)for(let k=0;k<U.length;k++)if(k!==i&&k!==j){let a=D2(U[i],U[k]),b=D2(U[j],U[k]);let c=primB(U[i].map((x,l)=>b*x+a*U[j][l]));centers.set(key(c),c)}
let all=new Map();for(let C of centers.values()){let m=D2(C,C),pairs=[];for(let i=0;i<U.length;i++){let p=U[i],q=primB(C.map((x,j)=>2n*D2(C,p)*x-m*p[j])),j=id.get(key(q));if(j!==undefined&&i<j)pairs.push([i,j])}
if(pairs.length<3)continue;let orth=(p,q)=>m*D2(U[p[0]],U[q[0]])===D2(C,U[p[0]])*D2(C,U[q[0]]);for(let i=0;i<pairs.length;i++)for(let j=i+1;j<pairs.length;j++)if(orth(pairs[i],pairs[j]))for(let k=j+1;k<pairs.length;k++)if(orth(pairs[i],pairs[k])&&orth(pairs[j],pairs[k])){let p=[pairs[i],pairs[j],pairs[k]],z=p.flat().sort((a,b)=>a-b);all.set(key(z),{C,p,z})}}
if(all.size!==27)throw Error('independent candidate count');
const S=[[100,35,5,2],[100,-5,-44,5],[156,100,-51,61]].map(p=>p.map(BigInt));let rows=S.map(X=>[...all.values()].filter(({C,p,z})=>{let m=D2(C,C),ds=p.map(([i])=>D2(C,U[i])),den=ds.reduce((a,b)=>a*b,1n),n=D2(X,C),s=p.reduce((sum,[i],j)=>{let z=(-m*D2(X,U[i])+n*ds[j])*(den/ds[j]);return sum+(z<0n?-z:z)},0n);if(s===n*den)throw Error('sample on boundary');return s<n*den}).map(x=>key(x.z)));
if(rows[1].length!==1||rows[2].length!==1||rows[1][0]===rows[2][0]||!rows[0].includes(rows[1][0])||!rows[0].includes(rows[2][0]))throw Error('no contradiction');
return {checks,vertices:VV.size,faces:N.length,edges,centers:centers.size,octahedra:all.size,rows};

// Output: {"checks":4960,"vertices":30,"faces":32,"edges":60,"centers":9361,"octahedra":27,"rows":[["0,1,2,6,7,8","0,1,2,9,10,11","0,2,14,20,26,29","0,2,15,19,27,28","0,1,2,3,6,9","0,1,2,3,4,5","1,5,8,11,14,19"],["0,1,2,3,4,5"],["0,1,2,6,7,8"]]}
})();
console.log(JSON.stringify(result));
