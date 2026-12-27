// Dec28 anisotropic Gram box certificate. Node.js or V8; exact scaled integer arithmetic.
const P=[[0,1,2,3,4,41,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,5,68,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66,67,42,69,70,71,72,73,74,75,76,77,78,79],[1,2,0,15,38,35,20,13,12,16,30,24,21,5,25,29,10,18,3,26,37,23,32,17,6,36,27,22,11,14,4,19,8,9,28,33,39,7,31,34,41,42,40,55,78,75,60,53,52,56,70,64,61,45,65,69,50,58,43,66,77,63,72,57,46,76,67,62,51,54,44,59,48,49,68,73,79,47,71,74],[30,10,4,7,19,3,26,38,24,37,14,39,17,25,16,18,0,5,8,34,2,27,6,28,35,12,33,29,32,20,31,36,9,21,23,15,22,13,11,1,70,50,44,47,59,43,66,78,64,77,54,79,57,65,56,58,40,45,48,74,42,67,46,68,75,52,73,69,72,60,71,76,49,61,63,55,62,53,51,41],[3,29,37,4,0,26,30,34,11,1,7,17,16,9,33,13,14,38,12,6,8,24,20,15,19,18,32,39,23,5,2,28,10,36,21,27,25,22,35,31,43,69,77,44,40,66,70,74,51,41,47,57,56,49,73,53,54,78,52,62,48,64,60,55,59,58,72,79,63,45,42,68,50,76,61,67,65,46,75,71]];
const rows=[[0,1,[0,1,2]],[0,1,[3,15,29,14,25,36,39,34,28,11,24,6,20,37,7,13,41,68,51,64,46,60,77,47,53,45,75,73,49,56,50,70,44,78,71,59,66,67,62,72,48,52,61,63,57,58,43,55,69,54,65,76,79,74,42,40,5,35,33,9,16,10,30,4,38,31,19,26,27,22,32,8,12,21,23,17,18]],[0,2,[0,30,31,36,22,6,26,33,21,27,29,20,2,4,19,34,23,28,32,9,37,13,25,12,17,41,50,54,56,40,70,71,76,62,46,66,73,61,67,69,60,68,72,49,77,53,65,52,57,45,43,47,78,51,79,5,3,7,38,11,39,1,10,14,16]],[0,2,[8,24,35,15,18]],[0,2,[42,44,59,74,63]],[0,2,[48,64,75,55,58]],[0,3,[0,3,4]],[0,3,[1,29,41,69,45,66,72,50,47,74,61,64,59,62,60,48,51,57,78,75,67,79,71,42,77,46,70,68,63,55,53,49,5,26,32,10,7,34,21,24,19,6,30,2,37,22,20,8,11,17,38,35,27,39,31,28,23,15,13,9]],[0,3,[12,16,14,33,36,25,18]],[0,3,[40,43,44]],[0,3,[52,56,54,73,76,65,58]],[1,2,[0,10,29,6,19,39]],[1,2,[1,16,2,30,38,28,22,24,5,18,32,33,12,23,34,21,26,35,3,37,7,4,31,25,8,11,36,27,15,17,13,14,9,20]],[1,2,[40,50,69,46,59,79]],[1,2,[41,56,42,70,78,68,62,64,45,58,72,73,52,63,74,61,66,75,43,77,47,44,71,65,48,51,76,67,55,57,53,54,49,60]],[1,3,[0,18,8,28,21,11,23,3,30,1,15,7,39,38,5,19,24,31,34,12,9]],[1,3,[2,20,32,16,29,13,33,25,17,4]],[1,3,[6,10,37,27,36,14,35,26,22]],[1,3,[40,58,48,68,61,51,63,43,70,41,55,47,79,78,45,59,67,76,54,75,66,62,46,50,77,64,71,74,52,49]],[1,3,[42,60,72,56,69,53,73,65,57,44]],[2,3,[0,5,6]],[2,3,[1,27,11,12,14,26,28,34,33,31,23,35,21,8,38,24,4,16,10,3,2,9,39,30,20,18,25,15,37,36,13,32]],[2,3,[7,19,22,29,17]],[2,3,[40,45,46]],[2,3,[41,67,51,52,54,66,68,74,73,71,63,75,61,48,78,64,44,56,50,43,42,49,79,70,60,58,65,55,77,62,69,57,47,59,76,53,72]]];
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const check=(t,msg)=>{if(!t)throw Error(msg)};
const A=Array.from({length:160},()=>Array(6).fill(-1));
rows.forEach(([a,b,r],i)=>{let k=pairs.findIndex(x=>x[0]===a&&x[1]===b);
 for(let t of r){for(let u of [t,80+P[a][t]]){check(A[u][k]===-1,"duplicate slot");A[u][k]=i}}});
check(A.every(a=>a.every(i=>i>=0)&&new Set(a).size===6),"960 distinct slots");
const counts=new Map(),degree=Array(25).fill(0);
for(let a of A){for(let i of a)degree[i]++; for(let k=0;k<3;k++){
 let q=[a[k],a[5-k]].sort((x,y)=>x-y).join(",");counts.set(q,(counts.get(q)||0)+1);
}}
check(counts.size===31&&[...counts.values()].reduce((s,x)=>s+x,0)===480,"graph count");
const incident=Array(25).fill(0);for(let [s,m] of counts){let [a,b]=s.split(",").map(Number);incident[a]+=m;incident[b]+=m}
check(incident.every((x,i)=>x===degree[i]),"owner budgets");
const match=[[0,20],[1,24],[2,17],[3,15],[4,18],[5,19],[6,11],[7,12],[9,13],[10,14]];
check(match.every(([i,j])=>counts.has([i,j].join(",")))&&new Set(match.flat()).size===20,"size ten matching");
const I=new Set([6,7,8,9,10,15,16,17,18,19,20,21,22,23,24]);
check([...counts.keys()].every(s=>!s.split(",").map(Number).every(x=>I.has(x))),"size fifteen independent");
const Gedges=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]];
const perms=[];function perm(a,b){if(!b.length){let sign=-1n;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(a[i]>a[j])sign=-sign;
 perms.push([a,sign]);return}for(let i=0;i<b.length;i++)perm([...a,b[i]],b.filter((_,j)=>i!==j))}perm([],[0,1,2,3]);
function det(x,D){const G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?D:0n));
 Gedges.forEach(([i,j],k)=>G[i][j]=G[j][i]=-x[k]);
 return perms.reduce((s,[a,sign])=>s+sign*a.reduce((m,j,i)=>m*G[i][j],1n),0n)}
function pair(a,b,D){return (a+2n*D)*(b+2n*D)*(4n*D*D-a*b)}
function grouped(e,D){const [a,b,c,d,f,g]=e, S=[a+d,b+f,c+g], p=[a*d,b*f,c*g];
 let v=16n*D**4n;for(let i=0;i<3;i++)v+=(8n*D*D-2n*p[i])*S[i]*D-p[i]*p[i];
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)v+=4n*D*D*S[i]*S[j]+2n*D*(p[i]*S[j]+p[j]*S[i])+2n*p[i]*p[j];
 return v+2n*D*(a*b*g+a*c*f+b*c*d+d*f*g)}
const D=4n, grid=[0n,1n,2n,4n,8n,16n,32n], n=grid.length, total=n**6;
const V=new Array(total);function digits(k){const out=[];for(let i=0;i<6;i++){out.push(k%n);k=Math.floor(k/n)}return out}
function id(a){return a.reduce((s,x,k)=>s+x*n**k,0)}
let good=0,bad=0;
for(let k=0;k<total;k++){let e=digits(k).map(i=>grid[i]), v=det(e.map(q=>q+D),D);check(v===grouped(e,D),"det expansion");V[k]=v}
for(let k=0;k<total;k++){let d=digits(k),e=d.map(i=>grid[i]), ps=[e[0]*e[3],e[1]*e[4],e[2]*e[5]];
 let candidates=[16n*D**4n,pair(e[0],e[3],D),pair(e[1],e[4],D),pair(e[2],e[5],D)],m=candidates.reduce((s,x)=>s<x?s:x);
 let exact=V[0];for(let mask=0;mask<64;mask++){let q=V[id(d.map((x,i)=>mask&(1<<i)?x:0))];if(q<exact)exact=q}
 check(exact===m,"universal box minimum");
 if(ps.every(x=>x<=4n*D*D)){good++}
 else {check(exact<0n&&m<0n,"obstruction");bad++}
}
const Q=9216n, lo=145n*Q/144n, hi=262225n, mid=65n*Q/16n;
check((hi-Q)*(lo-Q)<4n*Q*Q,"endpoints ordinary");
check(det([mid,lo,lo,mid,lo,lo],Q)===(mid+Q)**2n*(4n*lo*lo-(mid-Q)**2n),"midpoint determinant formula");
check(det([mid,lo,lo,mid,lo,lo],Q)<0n,"true length midpoint obstruction");
console.log(JSON.stringify({slots:960,oppositionOccurrences:480,distinctOppositionConstraints:counts.size,matching:match.length,independence:I.size,gridDeterminants:total,exactMinima:good,negativeObstructions:bad,ownerDegrees:degree,nonconvexity:true}));