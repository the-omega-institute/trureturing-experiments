// Exact layered octagon replay. All positions are cyclic labels, not projected owner IDs.
const n=8,assert=(b,m)=>{if(!b)throw Error(m)},K=(a,b)=>Math.min(a,b)*n+Math.max(a,b),P=e=>[Math.floor(e/n),e%n];
const bordering=(a,b)=>Math.abs(a-b)===1||Math.abs(a-b)===n-1;
const init=[15,23,31,38,39],path=[[15,2],[23,3],[39,30],[31,6],[38,29],[30,5],[3,21],[2,13],[5,14],[6,15],[29,20],[21,12],[13,38],[14,39],[12,23],[20,31]];
const pairSlots=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],I=[0,1,2,3];
const faceKey=t=>t.slice().sort((a,b)=>a-b).join(',');
function triangles(edges){let s=new Set(edges),out=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if([[i,j],[i,k],[j,k]].every(([a,b])=>bordering(a,b)||s.has(K(a,b))))out.push([i,j,k]);return out}
function parity(a){let v=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)v^=+(a[i]>a[j]);return v}
function cross(a,b){let [i,j]=P(a),[k,l]=P(b);return i<k&&k<j&&j<l||k<i&&i<l&&l<j}
const startTri=triangles(init);assert(startTri.length===6,'initial triangles');
let current=new Map(init.map(e=>[e,{birth:0,side:0}]));
let faces=new Map(startTri.map(t=>[faceKey(t),{port:'I:'+faceKey(t),t}]));
let cells=[],mates=[],completed=[];
function face(t,f){return t.filter((_,i)=>i!==f)}
function pair(old,g,f,t){const q=face(t,f);assert(faceKey(q)===faceKey(old.t),'face match');if(old.g!==undefined){assert((parity(q)^(f%2)^parity(old.t)^(old.f%2))===1,'orientation reversal');mates.push({a:old.g,f:old.f,b:g,h:f,p:cells[old.g].map(v=>t.indexOf(v))});}else mates.push({port:old.port,b:g,h:f,t:q})}
for(let z=0;z<path.length;z++){
 const [old,nw]=path[z],stamp=z+1,[a,b]=P(old);assert(current.has(old)&&!current.has(nw)&&cross(old,nw),'flip');
 const ts=triangles([...current.keys()]),adj=ts.filter(t=>t.includes(a)&&t.includes(b));assert(adj.length===2,'two incident triangles');
 const others=adj.map(t=>t.find(v=>v!==a&&v!==b));
 assert(K(...others)===nw,'new diagonal');
 // choose c so that cyclic orientation of (a,b,c) is positive; old face omit3 negative.
 const c=others.find(v=>parity([a,b,v])===0),d=others.find(v=>v!==c),t=[a,b,c,d];assert(c!==undefined&&d!==undefined,'orientation');
 cells.push(t);
 const life=current.get(old);completed.push({edge:old,birth:life.birth,death:stamp,sides:life.side});
 current.delete(old);
 const sides=new Set([K(a,c),K(a,d),K(b,c),K(b,d)]);
 for(const e of sides)if(current.has(e))current.get(e).side++;
 current.set(nw,{birth:stamp,side:0});
 for(const f of [2,3]){const q=face(t,f),key=faceKey(q),prev=faces.get(key);assert(prev,'old face');pair(prev,z,f,t);faces.delete(key)}
 for(const f of [0,1]){const q=face(t,f),key=faceKey(q);assert(!faces.has(key),'new face');faces.set(key,{g:z,f,t:q})}
 // every current layer genuinely triangulates octagon
 const next=triangles([...current.keys()]);assert(next.length===6&&next.every(t=>faces.has(faceKey(t))),'layer triangles');
}
assert([...current.keys()].sort((a,b)=>a-b).join()===init.join(),'return');
for(const [key,last] of faces){assert(last.g!==undefined,'final port used');mates.push({port:'F:'+key,b:last.g,h:last.f,t:last.t})}
assert(mates.length===38,'all 64 face occurrences with 12 external'); // 26 internal pairs + 12 ports
const parent=Array.from({length:cells.length*6+24},(_,i)=>i),find=x=>parent[x]===x?x:parent[x]=find(parent[x]),join=(x,y)=>parent[find(x)]=find(y);
const cornerParent=Array.from({length:cells.length*4+36},(_,i)=>i),cf=x=>cornerParent[x]===x?x:cornerParent[x]=cf(cornerParent[x]),cj=(x,y)=>cornerParent[cf(x)]=cf(y);
const portNames=['I','F'].flatMap(t=>startTri.map(q=>t+':'+faceKey(q)));
const portIdx=(name)=>portNames.indexOf(name);
const edgeIndex=(a,b)=>pairSlots.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b));
for(const mate of mates){
 if(mate.port){const u=portIdx(mate.port),t=mate.port.split(':')[1].split(',').map(Number);for(let i=0;i<3;i++){const a=cells[mate.b].indexOf(t[i]);assert(a>=0&&a!==mate.h,'port vertex');cj(4*mate.b+a,4*cells.length+3*u+i)}}
 else{const {a,b,f,h,p}=mate;for(let i=0;i<4;i++)if(i!==f)cj(4*a+i,4*b+p[i]);pairSlots.forEach(([i,j],e)=>{if(i===f||j===f)return;const r=edgeIndex(p[i],p[j]);assert(r>=0,'internal edge');join(6*a+e,6*b+r)})}
}
for(let u=0;u<6;u++)for(let v=0;v<3;v++)assert(cf(4*cells.length+3*u+v)===cf(4*cells.length+3*(u+6)+v),'initial corner connects to matching final');
// External ordinary sectors connect same side of each internal diagonal; boundary edge across I/F.
let portEdges=new Map();for(const mate of mates)if(mate.port){const g=mate.b,t=cells[g],f=mate.h,side=mate.port[0];pairSlots.forEach(([i,j],e)=>{if(i===f||j===f)return;const edge=K(t[i],t[j]),a=(bordering(...P(edge))?'B':side)+':'+edge;let x=6*g+e;if(portEdges.has(a))join(x,portEdges.get(a));else portEdges.set(a,x)})}
let owners=new Map();
for(let g=0;g<cells.length;g++){const t=cells[g];pairSlots.forEach(([i,j],e)=>{const r=find(6*g+e);if(!owners.has(r))owners.set(r,{count:0,pi:0,labels:new Set()});let x=owners.get(r);x.count++;x.pi+=+(i+j===1||i+j===5);x.labels.add(K(t[i],t[j]));})}
let external=new Set([...portEdges.values()].map(find)),temp=[...owners].filter(([r])=>!external.has(r));
assert(temp.length===11&&temp.every(([r,z])=>z.count===4&&z.pi===2&&z.labels.size===1),'temporary owners');
assert([...owners.values()].every(x=>x.labels.size===1),'no cross-label identification');
assert(external.size===18,'five split each side and eight boundary');
for(const [port,x] of portEdges){let z=owners.get(find(x));assert(z.pi===(port[0]==='B'?0:1),'external angle residual')}
const ends=[...current].map(([e,z])=>({edge:e,...z}));
assert(completed.filter(z=>z.birth>0).length===11&&completed.filter(z=>z.birth>0).every(z=>z.sides===2),'exact lifetime degree');
const births=Array(n).fill(0),deaths=Array(n).fill(0),corners=Array(n).fill(0);
for(let i=0;i<path.length;i++){P(path[i][0]).forEach(v=>deaths[v]++);P(path[i][1]).forEach(v=>births[v]++);cells[i].forEach(v=>corners[v]++)}
assert(births.every((b,v)=>b===deaths[v]&&2*b===corners[v]),'individual link Euler');
// Exact polynomial normal arithmetic in u=b−2>0, x=(u+2)/u.
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n)),neg=a=>a.map(x=>-x),mul=(a,b)=>{let q=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>q[i+j]+=x*y));return q};
const sign=a=>a.every(x=>x>=0n)&&a.some(x=>x>0n)?1:a.every(x=>x<=0n)&&a.some(x=>x<0n)?-1:0;
const zero=a=>a.every(x=>x===0n),U=[0n,1n],b=[2n,1n],G=[[U,neg(b),neg(b)],[neg(b),U,neg(b)],[neg(b),neg(b),U]];
const normals=Array(8);normals[0]=[[1n],[0n],[0n]];normals[1]=[[0n],[1n],[0n]];normals[7]=[[0n],[0n],[1n]];
for(const [i,j,old,k] of [[1,7,0,2],[2,7,1,3],[3,7,2,4],[4,7,3,6],[4,6,7,5]])normals[k]=normals[i].map((x,l)=>add(mul(b,add(x,normals[j][l])),neg(normals[old][l])));
function gram(i,j){let q=[0n];for(let a=0;a<3;a++)for(let c=0;c<3;c++)q=add(q,mul(mul(normals[i][a],G[a][c]),normals[j][c]));return q}
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(x=>[v,...x])):[[]]}
function determinant(g){let ix=g.map((_,i)=>i);return perms(ix).reduce((s,p)=>{let q=ix.reduce((a,i)=>mul(a,g[i][p[i]]),[1n]);return add(s,parity(p)?neg(q):q)},[0n])}
for(let i=0;i<8;i++){assert(sign(normals[i].reduce(add,[0n]))===1,'positive time orientation');for(let j=0;j<8;j++){const q=gram(i,j);if(i===j)assert(zero(add(q,neg(U))),'unit normal');else assert(sign(add(q,U))===-1,'positive separation')}}
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++)assert(sign(determinant([normals[i],normals[j],normals[k]]))===1,'cyclic triple sign');
for(const t of cells){let g=t.map(i=>t.map(j=>gram(i,j)));assert(zero(determinant(g)),'flat Gram');for(const [i,j] of pairSlots){let q=determinant(g.filter((_,a)=>a!==i).map(row=>row.filter((_,a)=>a!==j)));if((i+j)%2)q=neg(q);assert(sign(q)===(i+j===1||i+j===5?-1:1),'flat cofactor packet')}}
console.log(JSON.stringify({status:'PASS',initial:startTri,flips:cells,internalMates:mates.filter(x=>!x.port).length,ports:12,owners:owners.size,temporary:temp.map(([r,z])=>({edge:P([...z.labels][0]),degree:z.count})),completed,ends,births,corners}));
