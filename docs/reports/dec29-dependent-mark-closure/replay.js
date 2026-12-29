// Exact literal dependent-opposite CFMP carrier and graph/metric replay.
const ps=[[17,8,13,10,4,12,5,14,2,3,15,11,0,1,7,16,9,6],[6,1,8,16,10,0,17,2,7,15,4,5,11,14,13,9,3,12],[0,7,14,2,17,11,13,1,8,9,5,16,12,6,15,3,10,4],[7,12,2,3,5,16,1,0,9,14,10,17,6,13,8,15,4,11]];
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],n=18;
function assert(b,m){if(!b)throw Error(m)}
function dsu(N){let p=Array.from({length:N},(_,i)=>i);function find(i){return p[i]===i?i:p[i]=find(p[i]);}return {find,union(i,j){p[find(i)]=find(j)}}}
let U=dsu(12*n),C=dsu(2*n),V=dsu(8*n),phase=Array.from({length:2*n},()=>Array(4));let face=0;
for(let f=0;f<4;f++){assert(new Set(ps[f]).size===n,"permutation");for(let t=0;t<n;t++){let z=n+ps[f][t];phase[t][f]=z;phase[z][f]=t;C.union(t,z);for(let e=0;e<6;e++)if(!E[e].includes(f)){U.union(6*t+e,6*z+e);face++;}for(let a=0;a<4;a++)if(a!==f)V.union(4*t+a,4*z+a)}}
for(let t=0;t<2*n;t++)for(let f=0;f<4;f++)assert(phase[phase[t][f]][f]===t,"pair involution");
assert(new Set(Array.from({length:2*n},(_,i)=>C.find(i))).size===1,"dual");
assert(new Set(Array.from({length:8*n},(_,i)=>V.find(i))).size===4,"four links");
let orbit=new Map(),L=Array.from({length:2*n},(_,t)=>Array.from({length:6},(_,e)=>{let k=U.find(6*t+e);if(!orbit.has(k))orbit.set(k,orbit.size);return orbit.get(k)}));
let deg=Array(orbit.size).fill(0);L.flat().forEach(e=>deg[e]++);
assert(deg.join()==="12,36,24,12,36,24,12,12,12,12,12,12","degrees");
for(let v=0;v<4;v++){let o=new Set;for(let t=0;t<2*n;t++)for(let e=0;e<6;e++)if(E[e].includes(v))o.add(L[t][e]);assert(o.size===6,"link V");assert(o.size-3*n+2*n===-12,"link Euler");}
let rows=[0,7,10],cols=[3,6,9],eligible=rows.concat(cols),support=new Set(L.map(r=>r[0]+","+r[3]));
assert(support.size===6,"C6");for(let p of ["0,3","0,6","7,6","7,9","10,9","10,3"])assert(support.has(p),"actual edge");
let valid=0,covered=0,feasible=0,infeasible=0,dependentFeasible=0,dependentInfeasible=0,metricPanels=0,assignmentChecks=0;
for(let mask=0;mask<64;mask++){let M=eligible.filter((_,i)=>(mask>>i)&1),SetM=new Set(M);
let cov=new Set(L.filter(r=>r.every(x=>!SetM.has(x))).flat());if(cov.size!==orbit.size-M.length)continue;
covered++;let anchors=new Set(),edges=[],adj=new Map(M.map(e=>[e,[]]));for(let row of L){let m=row.filter(e=>SetM.has(e));assert(m.length<=2,"slots");if(m.length===1)anchors.add(m[0]);if(m.length===2){assert(SetM.has(row[0])&&SetM.has(row[3]),"opposite");edges.push(m);adj.get(m[0]).push(m[1]);adj.get(m[1]).push(m[0]);}}
let color=new Map(), ok=true;
for(let i of M)if(!color.has(i)){let Q=[i],part=new Set,odd=false;color.set(i,0);for(let j=0;j<Q.length;j++){let e=Q[j],v=color.get(e);if(anchors.has(e))part.add(v);for(let f of adj.get(e)){if(!color.has(f)){color.set(f,1-v);Q.push(f);}else if(color.get(f)===v)odd=true;}}if(part.size>1||(odd&&part.size))ok=false;}
let found=null;for(let a=0;a<3**M.length;a++){let t=a,z=Array(orbit.size).fill(0);for(let e of M){z[e]=t%3;t=Math.floor(t/3);}assignmentChecks++;if([...anchors].every(e=>z[e]===2)&&edges.every(([e,f])=>z[e]+z[f]===2)){found=z;break}}
assert(ok===!!found,"graph vs direct assignment");let dep=M.some(e=>!anchors.has(e));
if(ok){feasible++;if(dep)dependentFeasible++;for(let row of L){let e=row[0],f=row[3],count=Number(SetM.has(e))+Number(SetM.has(f));let r=1n+4n**BigInt(found[e]),o=1n+4n**BigInt(found[f]);if(count===0)assert((r-1n)*(o-1n)<16n,"unmarked regular");else assert((r-1n)*(o-1n)===16n,"exact finite boundary");for(let q=2n;q<=12n;q++){let A=(q-(SetM.has(e)?1n:0n))*(r-1n),B=(q-(SetM.has(f)?1n:0n))*(o-1n);assert(A*B<16n*q*q,"strict ordinary approach");metricPanels++;}}}
else{infeasible++;if(dep)dependentInfeasible++;}
if([0,3,6].every(e=>SetM.has(e))&&M.length===3){assert(ok&&dep&&found[0]===0&&found[3]===2&&found[6]===2,"dependent feasible literal");valid++}
if([0,10,3,9].every(e=>SetM.has(e))&&M.length===4){assert(!ok&&dep&&anchors.has(0)&&anchors.has(9),"dependent impossible literal");valid++}
}
assert(valid===2,"two witnesses");
console.log(JSON.stringify({face,owners:orbit.size,covered,feasible,infeasible,dependentFeasible,dependentInfeasible,assignmentChecks,metricPanels,valid}));
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]]}
const P=perms([0,1,2,3]);
function det(X,q){let M=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?q:0n));E.forEach(([i,j],e)=>M[i][j]=M[j][i]=-X[e]);let d=0n;for(let p of P){let iv=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)iv+=+(p[i]>p[j]);d+=(iv%2?-1n:1n)*p.reduce((z,j,i)=>z*M[i][j],1n)}return d;}
let detPanels=0,cancelPanels=0,escapePanels=0;
for(let q=2n;q<=16n;q++)for(let i=1n;i<=9n;i++){
 let r=q+i,a=2n*q+i,b=3n*q-i,o=10n*q+i*i,c=2n*q-i,d=3n*q+i;
 let G=det([r,a,b,o,c,d],q);let X=[r,a,b,o,c,d],P=[r*o,a*c,b*d],T=[r*a*d,r*b*c,a*b*o,c*d*o];
 let expanded=q**4n-q*q*X.reduce((z,x)=>z+x*x,0n)-2n*q*T.reduce((z,x)=>z+x,0n)+P.reduce((z,x)=>z+x*x,0n)-2n*(P[0]*P[1]+P[0]*P[2]+P[1]*P[2]);
 assert(G===expanded,"actual det expansion");detPanels++;
 let N=t=>q*(a*b+c*d)+r*(a*c+b*d)-(r*r-q*q)*t;
 let Sym=t=>2n*(2n*q)**2n*(q+r)-(r*r-q*q)*t;
 assert(N(o)-Sym(o)===N(10n**20n*o)-Sym(10n**20n*o),"large opposite exact cancellation");cancelPanels++;
}
for(let q=2n;q<=100n;q++){// baseline c=2, one shifted cosh ~q, the other ~16/q, scaled by rho=(q−1)/q.
 let den=q*q;let r=den+q*q*(q-1n),o=den+16n*(q-1n),c=2n*den;
 let gap=16n*den*den-(r-den)*(o-den);
 assert(gap>0n&&det([r,c,c,o,c,c],den)<0n,"escaping ordinary");
 for(let x of [r,o]){let D=(x*x+2n*c*c-den*den)*den+2n*x*c*c;
 let plus=(x+den)*gap;
 assert(plus>0n&&plus*2n*den*den<=gap*D,"uniform cosine pi approach");
 escapePanels++}
}
console.log(JSON.stringify({detPanels,cancelPanels,escapePanels}));
