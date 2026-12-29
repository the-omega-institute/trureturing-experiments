// Exact arithmetic replay on raw protected CFMPLiteralBoundaryCarrier face mates.
const assert=(b,m)=>{if(!b)throw Error(m)};
const mate=[[9,10,12,13],[10,11,13,14],[11,9,16,15],[12,13,15,9],[13,14,11,17],[14,12,9,16],[15,16,17,10],[16,17,14,12],[17,15,10,11],[0,2,5,3],[1,0,8,6],[2,1,4,8],[3,5,0,7],[4,3,1,0],[5,4,7,1],[6,8,3,2],[7,6,2,5],[8,7,6,4]];
const edges=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]];
const ab=[[0,5],[0,5],[1,5],[1,6],[2,6],[1,6],[2,7],[0,7],[2,7],[1,5],[2,5],[2,5],[0,6],[0,6],[0,6],[1,7],[1,7],[2,7]];
const labels=ab.map(([a,b])=>[a,3,4,b,8,9]);
const parent=Array.from({length:108},(_,i)=>i);
function find(i){return parent[i]===i?i:parent[i]=find(parent[i]);}
function union(i,j){parent[find(i)]=find(j);}
let faceChecks=0;
for(let t=0;t<18;t++)for(let f=0;f<4;f++){let u=mate[t][f];assert(mate[u][f]===t&&u!==t,"mate");for(let e=0;e<6;e++)if(!edges[e].includes(f)){union(6*t+e,6*u+e);faceChecks++;}}
const own=new Map(), dg=Array(10).fill(0);
for(let t=0;t<18;t++)for(let e=0;e<6;e++){let x=find(6*t+e),y=labels[t][e];assert(!own.has(x)||own.get(x)===y,"owner match");own.set(x,y);dg[y]++;}
assert(own.size===10&&new Set(own.values()).size===10,"quotient");assert(dg.join()==="6,6,6,18,18,6,6,6,18,18","degree");
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]]}
const ps=perms([0,1,2,3]);function det(x){let M=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1n:0n));edges.forEach(([i,j],e)=>M[i][j]=M[j][i]=-x[e]);let s=0n;for(let p of ps){let inv=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)inv+=+(p[i]>p[j]);s+=(inv%2?-1n:1n)*p.reduce((z,j,i)=>z*M[i][j],1n)}return s}
function raw(r,o){return [8n+8n*r-(r*r-1n)*o,r*r+8n*r+7n]}
let panels=0;for(let r=1n;r<=51n;r++)for(let o=1n;o<=51n;o++){let d=det([r,2n,2n,o,2n,2n]);assert(d===(1n+r)*(1n+o)*((r-1n)*(o-1n)-16n),"block determinant");let [N,D]=raw(r,o);assert((N<=-D)===(r>1n&&(r-1n)*(o-1n)>=16n),"pi threshold");panels++}
let cross=0,single=0,empty=0,rows=0,certs=0;
for(let mask=0;mask<64;mask++){const M=new Set([0,1,2,5,6,7].filter((_,i)=>(mask>>i)&1));if([0,1,2].every(x=>M.has(x))||[5,6,7].every(x=>M.has(x)))continue;
 const ordinary=labels.filter(row=>row.every(e=>!M.has(e)));
 const pinned=new Set(ordinary.flat());assert(pinned.size===10-M.size,"ordinary cover");
 for(let e of M){assert(labels.some(row=>row.includes(e)&&row.filter(j=>M.has(j)).length===1),"single witness");certs++}
 let both=false;for(let row of labels){let count=row.filter(e=>M.has(e)).length;let x=row.map(e=>M.has(e)?17n:2n);let d=det(x);assert((count===0&&d<0n)||(count===1&&d===0n)||(count===2&&d>0n),"sign");if(count>0){for(let e of [0,3]){let [N,D]=raw(x[e],x[3-e]);assert(N<=-D,"pi packet");}}both ||= count===2;rows++;}
 if(both){cross++;assert(labels.some(row=>row.filter(e=>M.has(e)).length===2),"collision");assert(det([17n,2n,2n,17n,2n,2n])>0n,"strict barrier");}
 else if(M.size){single++;for(let r=2n;r<17n;r++)for(let row of labels){let x=row.map(e=>M.has(e)?r:2n);assert(det(x)<0n,"approach");panels++;}}
 else empty++;
}
assert(cross===36&&single===12&&empty===1,"counts");
console.log(JSON.stringify({faceChecks,quotientOwners:own.size,panels,cross,single,empty,rows,certs}));

let rationalPanels=0, mixedStrict=0, approach=0;
function scaledDet(X,q){let M=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?q:0n));edges.forEach(([i,j],e)=>M[i][j]=M[j][i]=-X[e]);let ret=0n;for(let p of ps){let inv=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)inv+=+(p[i]>p[j]);ret+=(inv%2?-1n:1n)*p.reduce((z,j,i)=>z*M[i][j],1n)}return ret}
for(let q=1n;q<=12n;q++)for(let p=q+1n;p<=q+20n;p++){let den=q*(p-q),C=p*(p-q),R=den+4n*p*p;
 assert(R>C,"threshold > c");for(let r of [C,R,R-1n,R+1n])for(let o of [C,R,R-1n,R+1n]){let d=scaledDet([r,C,C,o,C,C],den);assert(d===(den+r)*(den+o)*((r-den)*(o-den)-4n*C*C),"scaled block");let N=2n*C*C*(den+r)-(r*r-den*den)*o,D=(r*r+2n*C*C-den*den)*den+2n*r*C*C;
 assert(N+D===(r+den)*(4n*C*C-(r-den)*(o-den)),"scaled raw"); rationalPanels++;}
 assert(scaledDet([R,C,C,R,C,C],den)>0n,"double strict");mixedStrict++;
 assert(scaledDet([R-1n,C,C,C,C,C],den)<0n,"single approach");approach++;}
console.log(JSON.stringify({rationalPanels,mixedStrict,approach}));
