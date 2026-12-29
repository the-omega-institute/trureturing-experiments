const assert=(b,m)=>{if(!b)throw Error(m)};
const bits=x=>{let c=0;for(;x;x>>=1)c+=x&1;return c};
const pairs=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pairs.push([i,j]);
const idx=(a,b)=>pairs.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
function mul(g,h){const v=g&15,w=h&15;let c=(g>>4)^(h>>4);pairs.forEach(([i,j],k)=>{if(v>>j&1 && w>>i&1)c^=1<<k});return(v^w)|(c<<4)}
const s=i=>1<<i, I=[0,1,2,3], n0=1024;
function DSU(n){let p=Array.from({length:n},(_,i)=>i);return {f:function f(x){return p[x]===x?x:p[x]=f(p[x])},u(a,b){a=this.f(a);b=this.f(b);p[a]=b}}}
function parity(a){let k=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)k+=+(a[i]>a[j]);return k%2}
const cells=Array.from({length:n0},(_,g)=>({ori:bits(g&15)%2, len:Array(6).fill(0),angle:Array(6).fill(1),f:Array.from({length:4},(_,i)=>({g:mul(g,s(i)),p:I.slice()}))}));
function pair(a,i,b,j,p){const q=I.map(k=>p.indexOf(k));assert(p[i]===j,'mate');cells[a].f[i]={g:b,p};cells[b].f[j]={g:a,p:q}}
function insert(g1,i1,g2,i2,h1,h2,old,typ){
 const [v,w]=old, c=I.find(k=>k!==i1&&k!==v&&k!==w),d=I.find(k=>k!==i2&&k!==v&&k!==w);
 const A=cells.length,B=A+1;
 const len=[typ,0,0,0,0,1-typ],angle=[4,0,0,0,0,4];
 cells.push({ori:0,len:len.slice(),angle:angle.slice(),f:[]},{ori:1,len:len.slice(),angle:angle.slice(),f:[]});
 const p=[v,w,c,i1],q=[v,w,i2,d];
 const derived=(g,f,k,r)=>cells[g].ori^(f%2)^(k%2)^parity(r.filter((_,l)=>l!==f))^1;
 cells[A].ori=derived(g1,3,i1,p);cells[B].ori=cells[A].ori^1;
 pair(A,3,g1,i1,p);pair(A,2,g2,i2,q);pair(B,3,h1,i1,p);pair(B,2,h2,i2,q);pair(A,0,B,0,I.slice());pair(A,1,B,1,I.slice());
 return [A,B]
}
function check(k){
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
assert(owners.size===768+2*k,'owner count');assert(links.size===64,'links');assert([...links.values()].every(z=>z.v.size-z.f/2===-8),'link Euler');assert([...owners.values()].every(z=>z.a===8&&z.ep.size===2),'turn and endpoints');
const uncovered=[...owners].filter(([r,z])=>!z.ord);assert(uncovered.length===(k?2*k-1:0)&&uncovered.every(([r,z])=>z.n===2),'uncovered');
const graph=new Map();for(let g=n0;g<n;g++){const u=E.f(6*g),v=E.f(6*g+5);for(const [a,b] of [[u,v],[v,u]]){if(!graph.has(a))graph.set(a,[]);graph.get(a).push(b)}}
if(k){const ends=[...graph].filter(([r,z])=>z.length===1);assert(ends.length===2&&ends.every(([r])=>owners.get(r).ord),'ends');let p=-1,x=ends[0][0],seen=new Set();while(x!==undefined){assert(!seen.has(x),'cycle');seen.add(x);const y=graph.get(x).find(z=>z!==p);p=x;x=y}assert(seen.size===2*k+1,'path')};
return {k,cells:n,owners:owners.size,links:links.size,uncovered:uncovered.length}
}
// Exact arithmetic Q(sqrt2), using twice-scaled values X=2+sqrt2,Y=18+12sqrt2.
const addQ=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[0],-a[1]],mult=(a,b)=>[a[0]*b[0]+2n*a[1]*b[1],a[0]*b[1]+a[1]*b[0]],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const X=[2n,1n],Y=[18n,12n],two=[2n,0n],four=[4n,0n];
const perms=a=>a.length===0?[[]]:a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[v,...p]));
function det(M){return perms(I).reduce((s,p)=>{let t=I.reduce((v,i)=>mult(v,M[i][p[i]]),[1n,0n]);return addQ(s,parity(p)?neg(t):t)},[0n,0n])}
for(const [r,o] of [[X,Y],[Y,X]]){let M=I.map(i=>I.map(j=>i===j?two:neg(i+j===1?r:i+j===5?o:X)));assert(eq(det(M),[0n,0n]),'flat gram');const D=addQ(addQ(mult(r,r),mult([2n,0n],mult(X,X))),addQ(mult(r,mult(X,X)),neg(four))); // 4D: r²+2x² + r*x² (scaled variables) -4
const N=addQ(addQ(mult([2n,0n],mult(X,X)),mult(r,mult(X,X))),neg(mult(addQ(mult(r,r),neg(four)),o).map(x=>x/2n)));assert(eq(N,neg(D)),'selected raw -1')}
const out=[check(0)];
const g0=0,g1=s(2),g2=mul(g1,s(3)),g3=mul(g2,s(2)),g4=mul(g3,s(3)),g5=mul(g4,s(2));assert(g4!==g0,'half');
let [A,B]=insert(g1,2,g4,2,g0,g5,[0,1],0);out.push(check(1));
for(let k=2;k<=6;k++){[A,B]=insert(A,0,A,1,B,B,[2,3],(k-1)%2);out.push(check(k))}
console.log(JSON.stringify(out));
