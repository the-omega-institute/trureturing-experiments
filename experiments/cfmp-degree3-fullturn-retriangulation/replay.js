function run(p){
const assert=(b,m)=>{if(!b)throw Error(m)};
const pairs=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pairs.push([i,j]);
const idx=(a,b)=>pairs.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
const mod=(a,p)=>(a%p+p)%p;function mul(g,h){return 2*mod((g>>1)+(g%2?-1:1)*(h>>1),p)+((g^h)&1)}
const s=i=>2*i+1, I=[0,1,2,3], n0=2*p;
function DSU(n){let p=Array.from({length:n},(_,i)=>i);return {f:function f(x){return p[x]===x?x:p[x]=f(p[x])},u(a,b){a=this.f(a);b=this.f(b);p[a]=b}}}
function parity(a){let k=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)k+=+(a[i]>a[j]);return k%2}
const cells=Array.from({length:n0},(_,g)=>({ori:g%2, len:Array(6).fill(0),angle:Array(6).fill(1),f:Array.from({length:4},(_,i)=>({g:mul(g,s(i)),p:I.slice()}))}));
function pair(a,i,b,j,p){const q=I.map(k=>p.indexOf(k));assert(p[i]===j,'mate');cells[a].f[i]={g:b,p};cells[b].f[j]={g:a,p:q}}
// polynomial arithmetic in h=x−1; every Gram entry scaled by h²
const addQ=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n)),neg=a=>a.map(x=>-x),mult=(a,b)=>{let q=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>q[i+j]+=x*y));return q};
const h=[0n,1n],x=[1n,1n],unit=[0n,0n,1n],yn=addQ(addQ(mult([4n],mult(x,x)),x),[-1n]),X=mult(x,unit),Y=mult(yn,h),Z=addQ(mult(mult([2n],x),addQ(mult(x,h),yn)),neg(X)),nums=[X,Y,Z];
const perms=a=>a.length===0?[[]]:a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[v,...p]));
function detAny(M){const ii=M.map((_,i)=>i);return perms(ii).reduce((s,p)=>{let t=ii.reduce((v,i)=>mult(v,M[i][p[i]]),[1n]);return addQ(s,parity(p)?neg(t):t)},[0n])}
function signPoly(q){if(q.every(c=>c>=0n)&&q.some(c=>c>0n))return 1;if(q.every(c=>c<=0n)&&q.some(c=>c<0n))return -1;return 0}
for(const v of nums)assert(signPoly(addQ(v,neg(unit)))===1,'length>1');
const baseG=I.map(i=>I.map(j=>i===j?unit:neg(nums[i+j===5?1:0])));assert(detAny(baseG).every(c=>c===0n),'pillow det');for(const [a,b] of pairs){let co=detAny(baseG.filter((_,i)=>i!==a).map(r=>r.filter((_,j)=>j!==b)));if((a+b)%2)co=neg(co);assert(signPoly(co)===(a+b===1||a+b===5?-1:1),'pillow sign');}assert(signPoly(addQ(Z,neg(X)))===1,'two distinct roots');
// Pair cuts by explicit oriented endpoint maps. Old positions a,b chosen in each sector1 side.
// cut f1 on t1, cut f2 on t2. Sector1 consists actual t1,...,t2 path around that edge.
function pillow(t1,f1,u,t2,f2,v){
 const m1=cells[t1].f[f1],m2=cells[t2].f[f2],h1=m1.g,h2=m2.g;
 const A=cells.length,B=A+1,pm=[...u,I.find(k=>k!==f1&&!u.includes(k)),f1],q=[...v,f2,I.find(k=>k!==f2&&!v.includes(k))];
 const pp=pm.map(k=>m1.p[k]),qq=q.map(k=>m2.p[k]);
 const lens=[0,0,0,0,0,1],angles=[p,0,0,0,0,p];
 const orientation=cells[t1].ori^1^(3%2)^(f1%2)^parity(pm.slice(0,3));
 cells.push({ori:orientation,len:lens.slice(),angle:angles.slice(),f:[]},{ori:orientation^1,len:lens.slice(),angle:angles.slice(),f:[]});
 pair(A,3,t1,f1,pm);pair(A,2,t2,f2,q);pair(B,3,h1,m1.p[f1],pp);pair(B,2,h2,m2.p[f2],qq);pair(A,0,B,0,I.slice());pair(A,1,B,1,I.slice());return [A,B]
}
function follow(t,entry,uv,steps){let g=t,f=entry,u=uv;let visited=[];
 for(let k=0;k<steps;k++){let leave=I.find(i=>i!==f&&!u.includes(i));visited.push([g,f,leave,u,cells[g].angle[idx(...u)]]); if(k===steps-1)return {g,leave,u,visited};let m=cells[g].f[leave];g=m.g;f=m.p[leave];u=u.map(i=>m.p[i]);}
}
const g1=s(2),oldPath=follow(g1,2,[0,1],p);assert(oldPath.visited.every(z=>z[0]<n0&&z[4]===1),'first regular p');
let [A,B]=pillow(g1,2,[0,1],oldPath.g,oldPath.leave,oldPath.u);
const path=follow(g1,2,[0,3],p);assert(path.visited.every(z=>z[0]<n0&&z[4]===1),'second regular p');
let [C,D]=pillow(g1,2,[0,3],path.g,path.leave,path.u);
assert(cells[A].f[3].g===D,'shared A D');
const oldA=A,oldD=D; const mapA=[0,1,2,3],mate=cells[A].f[3],mapD=I.map(k=>k===mate.p[3]?4:mate.p.indexOf(k));
assert(mapD.includes(4),'map');
const L5=new Map(),K=(a,b)=>[Math.min(a,b),Math.max(a,b)].join(',');
function addEdges(g,map){pairs.forEach(([a,b],e)=>{const key=K(map[a],map[b]);if(L5.has(key))assert(L5.get(key)===cells[g].len[e],'old shared');L5.set(key,cells[g].len[e])})}
addEdges(A,mapA);addEdges(D,mapD);L5.set('3,4',2);
function flat(map){const L=pairs.map(([a,b])=>L5.get(K(map[a],map[b]))),G=I.map(i=>I.map(j=>i===j?unit:neg(nums[L[idx(i,j)]])));assert(detAny(G).every(c=>c===0n),'new flat det');
 const angle=pairs.map(([a,b])=>{let co=detAny(G.filter((_,i)=>i!==a).map(r=>r.filter((_,j)=>j!==b)));if((a+b)%2)co=neg(co);let s=signPoly(co);assert(s!==0,'cofactor');return s<0?p:0});assert(angle.reduce((s,x)=>s+x,0)===2*p,'flat packet');return {len:L,angle};
}
const maps=[[0,1,3,4],[0,2,3,4],[1,2,3,4]],newcells=maps.map(flat);
const amounts=(panels)=>{let out=new Map();for(const [map,angle] of panels)pairs.forEach(([a,b],e)=>{let key=K(map[a],map[b]);out.set(key,(out.get(key)||0)+angle[e])});return out};
const before=amounts([[mapA,cells[A].angle],[mapD,cells[D].angle]]),after=amounts(maps.map((map,i)=>[map,newcells[i].angle]));
for(const [key,a] of after)assert(a===(key==='3,4'?2*p:before.get(key)),'angle sum local '+key);
const oldMaps=new Map([[A,mapA],[D,mapD]]),oldIds=[A,D],newIds=[A,D,cells.length];
const boundary=[];for(const g of oldIds){const map=oldMaps.get(g);for(let f=0;f<4;f++){let m=cells[g].f[f];if(oldIds.includes(m.g))continue;boundary.push({labels:map.filter((_,i)=>i!==f).sort((a,b)=>a-b).join(','),g:m.g,j:m.p[f],map:map.map((v,i)=>[v,m.p[i]]),ori:cells[g].ori})}}
assert(boundary.length===6,'bipyramid');
newIds.forEach((g,k)=>cells[g]={ori:-1,...newcells[k],f:[]});
for(let k=0;k<3;k++){let g=newIds[k],map=maps[k];for(let f=0;f<4;f++){
 let face=map.filter((_,i)=>i!==f).sort((a,b)=>a-b).join(','),bd=boundary.find(b=>b.labels===face);
 if(!bd)continue;let p=map.map((v,i)=>i===f?bd.j:bd.map.find(q=>q[0]===v)[1]);let ori=cells[bd.g].ori^1^(f%2)^(bd.j%2)^parity(p.filter((_,i)=>i!==f));if(cells[g].ori===-1)cells[g].ori=ori;assert(cells[g].ori===ori,'new boundary orientation');pair(g,f,bd.g,bd.j,p)
}}
for(let k=0;k<3;k++)for(let l=k+1;l<3;l++){let g=newIds[k],h=newIds[l],a=maps[k],b=maps[l],f=a.findIndex(v=>!b.includes(v)),j=b.findIndex(v=>!a.includes(v)),p=a.map((v,i)=>i===f?j:b.indexOf(v));pair(g,f,h,j,p)}
function check(){
const n=cells.length,E=DSU(6*n),V=DSU(4*n),D=DSU(12*n),T=DSU(n);
for(let g=0;g<n;g++)for(let i=0;i<4;i++){
 const {g:h,p}=cells[g].f[i],j=p[i],rev=cells[h].f[j];
 assert(rev.g===g&&I.every(v=>rev.p[p[v]]===v),'involution');
 assert((cells[g].ori^cells[h].ori^(i%2)^(j%2)^parity(p.filter((_,l)=>l!==i)))===1,'orientation');
 T.u(g,h);for(let v=0;v<4;v++)if(v!==i)V.u(4*g+v,4*h+p[v]);
 pairs.forEach(([a,b],e)=>{if(a===i||b===i)return;const f=idx(p[a],p[b]);E.u(6*g+e,6*h+f);assert(cells[g].len[e]===cells[h].len[f],'shared length');const [c,d]=pairs[f];D.u(12*g+2*e,12*h+2*f+(p[a]===c?0:1));D.u(12*g+2*e+1,12*h+2*f+(p[b]===c?0:1))});
}
assert(new Set(cells.map((_,g)=>T.f(g))).size===1,'dual');
const owners=new Map(),links=new Map();for(let g=0;g<n;g++){for(let v=0;v<4;v++){let q=V.f(4*g+v);if(!links.has(q))links.set(q,{f:0,v:new Set()});links.get(q).f++}
for(let e=0;e<6;e++){const [a,b]=pairs[e],r=E.f(6*g+e),u=D.f(12*g+2*e),v=D.f(12*g+2*e+1);assert(u!==v,'reversal');if(!owners.has(r))owners.set(r,{n:0,a:0,ep:new Set(),ord:false});const z=owners.get(r);z.n++;z.a+=cells[g].angle[e];z.ep.add(u);z.ep.add(v);z.ord||=g<n0;links.get(V.f(4*g+a)).v.add(u);links.get(V.f(4*g+b)).v.add(v)}}
assert(owners.size===11,'owner count');assert(links.size===4,'links');assert([...links.values()].every(z=>z.v.size-z.f/2===3-p),'link Euler');assert([...owners.values()].every(z=>z.a===2*p&&z.ep.size===2),'turn and endpoints');
const uncovered=[...owners].filter(([r,z])=>!z.ord);const U=new Set(uncovered.map(([r])=>r));const inc=(g)=>pairs.map((_,e)=>E.f(6*g+e));const uB=inc(B).filter(r=>U.has(r)),uC=inc(C).filter(r=>U.has(r));assert(uB.length===1&&uC.length===1&&uB[0]!==uC[0],'distinct singleton anchors');assert(cells[B].len.filter(n=>n===1).length===1&&cells[C].len.filter(n=>n===1).length===1,'singleton lengths');const zz=inc(newIds[0])[5];assert(zz!==uB[0]&&zz!==uC[0]&&newIds.every(g=>inc(g).includes(zz)),'third new owner');assert(uncovered.length===3&&uncovered.every(([r,z])=>z.n===3),'uncovered degree');const histogram=new Map();for(const z of owners.values())histogram.set(z.n,(histogram.get(z.n)||0)+1);assert(histogram.size===5&&histogram.get(3)===3&&histogram.get(p+1)===2&&histogram.get(p+2)===2&&histogram.get(2*p+3)===3&&histogram.get(2*p+6)===1,'degree histogram');return {cells:n,owners:owners.size,links:links.size,uncovered:uncovered.map(([r,z])=>[r,z.n]),degreeCounts:Object.fromEntries([...new Set([...owners.values()].map(z=>z.n))].sort((a,b)=>a-b).map(d=>[d,[...owners.values()].filter(z=>z.n===d).length])),local:newIds.map((g,i)=>({g,map:maps[i],len:cells[g].len,angle:cells[g].angle,owners:pairs.map((_,e)=>E.f(6*g+e))})),first:oldIds, second:[C,oldD],path:path.visited}
}


return check()}
console.log(JSON.stringify([5,7,11,13,17,19,23].map(run)));
