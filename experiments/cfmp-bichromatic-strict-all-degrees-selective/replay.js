const P=(...a)=>new Map(a.map(([i,j,c])=>[100*i+j,BigInt(c)])),C=n=>P([0,0,n]),U=P([1,0,1]),X=P([1,0,1],[2,0,1]),Y=P([2,0,4],[1,0,9],[0,0,4],[0,1,1]);
function add(...ps){let q=new Map();for(let p of ps)for(let [k,c] of p){let v=(q.get(k)||0n)+c;if(v)q.set(k,v);else q.delete(k)}return q}
function neg(p){return new Map([...p].map(([k,c])=>[k,-c]))}function mul(...ps){let q=C(1);for(let p of ps){let z=new Map();for(let [i,a] of q)for(let [j,b] of p){let k=i+j,v=(z.get(k)||0n)+a*b;if(v)z.set(k,v);else z.delete(k)}q=z}return q}
const le=p=>[...p.values()].every(c=>c<=0n),ge=p=>[...p.values()].every(c=>c>=0n);
function DN(r,a,b,o,c,d){let D1=add(mul(U,add(mul(r,r),mul(a,a),mul(d,d),neg(mul(U,U)))),mul(C(2),r,a,d)),D2=add(mul(U,add(mul(r,r),mul(b,b),mul(c,c),neg(mul(U,U)))),mul(C(2),r,b,c)),N=add(mul(U,add(mul(a,b),mul(c,d))),mul(r,add(mul(a,c),mul(b,d))),neg(mul(add(mul(r,r),neg(mul(U,U))),o)));return [N,D1,D2]}

const assert=(p,m)=>{if(!p)throw Error(m)};
let coeffChecks=0,poly=[];
for(let z of [4,5,6,12,20]){
 let [a,b,o,c,d]=Array.from({length:5},(_,i)=>z>>i&1?Y:X),[N,D1,D2]=DN(Y,a,b,o,c,d),f=add(mul(N,N),neg(mul(D1,D2)));
 assert(le(N)&&ge(f)&&[...f].some(([k,v])=>k%100===0&&v>0n),"strict opposite-high nonordinary");
 coeffChecks+=N.size+f.size;poly.push([z,N.size,f.size,[...f].filter(([k,v])=>k%100===0&&v>0n).sort((a,b)=>a[0]-b[0])[0].map(String)]);
}
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],K=(a,b)=>E.findIndex(x=>x.includes(a)&&x.includes(b));
function verify(data,wantedRows,wantedDeg,num,den){
 const mates=Array(12).fill(null);
 for(let [t,f,s,g,p] of data){
  assert(new Set(p).size===4&&p[f]===g,"vertex permutation");
  assert(p.reduce((z,v,i)=>z+p.slice(i+1).filter(w=>w<v).length,0)%2===1,"orientation");
  assert(t*4+f!==s*4+g&&!mates[4*t+f]&&!mates[4*s+g],"unique actual faces");
  let inv=Array(4);p.forEach((v,k)=>inv[v]=k);mates[4*t+f]=[s,g,p];mates[4*s+g]=[t,f,inv];
 }
 assert(mates.every(Boolean),"complete pairing");
 let graph=Array.from({length:18},()=>[]),linkCorner=Array.from({length:12},()=>[]),linkEnds=Array.from({length:48},()=>[]);
 for(let t=0;t<3;t++)for(let f=0;f<4;f++){
  let [s,g,p]=mates[4*t+f],back=mates[4*s+g];assert(back[0]===t&&back[1]===f&&p.every((v,i)=>back[2][v]===i),"inverse pairing");
  for(let j=0;j<6;j++){let [a,b]=E[j];if(a===f||b===f)continue;let k=K(p[a],p[b]);graph[6*t+j].push([6*s+k,+(p[a]>p[b])]);}
  for(let a=0;a<4;a++)if(a!==f){linkCorner[4*t+a].push(4*s+p[a]);for(let b=0;b<4;b++)if(b!==a&&b!==f)linkEnds[16*t+4*a+b].push(16*s+4*p[a]+p[b]);}
 }
 let owners=Array(18).fill(-1),signs=Array(18).fill(-1),deg=[];
 for(let a=0;a<18;a++)if(owners[a]===-1){let e=deg.length,Q=[a];owners[a]=e;signs[a]=0;
  for(let i=0;i<Q.length;i++){let u=Q[i];assert(graph[u].length===2,"2-regular edge");
    for(let [v,z] of graph[u]){if(owners[v]===-1){owners[v]=e;signs[v]=signs[u]^z;Q.push(v)}else assert(owners[v]===e&&signs[v]===(signs[u]^z),"no edge reversal");}}
  deg.push(Q.length);}
 let rows=Array.from({length:3},(_,t)=>owners.slice(6*t,6*t+6));assert(JSON.stringify(rows)===JSON.stringify(wantedRows)&&JSON.stringify(deg)===JSON.stringify(wantedDeg),"actual rows");
 function comp(G,active,k){let seen=new Set(),count=0;for(let a of active){assert(G[a].length===k,"link degree");if(seen.has(a))continue;let Q=[a];seen.add(a);for(let i=0;i<Q.length;i++)for(let v of G[Q[i]])if(!seen.has(v)){seen.add(v);Q.push(v)}count++;}return count}
 let links=comp(linkCorner,Array.from({length:12},(_,i)=>i),3),ends=comp(linkEnds,Array.from({length:48},(_,i)=>i).filter(i=>((i>>2)&3)!==(i&3)),2);
 assert(links===1&&ends===4&&ends-18+12===-2,"genus2");
 let D=deg[0]*deg[1],max=0;for(let row of rows)for(let p=0;p<4;p++){let z=0;for(let j=0;j<6;j++)if(E[j].includes(p))z+=2*D/deg[row[j]];max=Math.max(max,z)}
 assert(max*den===num*D&&max<D,"exact strict corner budget");
 return {rows,deg,links,ends,chi:-2,maxCorner:[num,den]};
}
let c3=verify([[2,3,0,3,[0,2,1,3]],[1,2,0,0,[2,1,0,3]],[0,1,2,2,[3,2,0,1]],[0,2,2,1,[2,3,1,0]],[1,1,1,0,[2,0,3,1]],[1,3,2,0,[1,2,3,0]]],[[0,0,0,0,0,1],[1,0,0,0,0,0],[0,0,0,0,0,1]],[15,3],14,15);
let c4=verify([[0,0,1,0,[0,3,2,1]],[2,0,1,2,[2,3,1,0]],[0,2,1,1,[0,2,1,3]],[2,3,2,2,[3,0,1,2]],[2,1,0,1,[0,1,3,2]],[1,3,0,3,[2,1,0,3]]],[[0,0,1,0,0,0],[0,0,1,0,0,0],[0,1,0,0,1,0]],[14,4],11,14);
console.log(JSON.stringify({status:"PASS",coeffChecks,poly,c3,c4}));
