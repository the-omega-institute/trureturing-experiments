// Exact cubic reconstruction and regular CPSD lift over a rational metric.
const h=[1n,2n,3n], q=(a,b=1n)=>{if(b===0n)throw Error("zero");if(b<0){a=-a;b=-b}let x=a<0?-a:a,y=b;while(y){let t=x%y;x=y;y=t}return [a/x,b/x]},add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),eq=(a,b)=>a[0]*b[1]===a[1]*b[0],sum=A=>A.reduce(add,q(0n));
const mk=(u,v)=>h.map((_,i)=>h.map((hj,j)=>(u[i]*u[j]+v[i]*v[j])*hj));
const tr=A=>A.reduce((s,r,i)=>s+r[i],0n),trprod=(A,B)=>A.reduce((s,r,i)=>s+r.reduce((t,x,j)=>t+x*B[j][i],0n),0n);
const det=A=>A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);
let mon=[];for(let i=0;i<5;i++)for(let j=i;j<5;j++)for(let k=j;k<5;k++)mon.push([i,j,k]);
let seed=41n;const rnd=()=>{seed=(1103515245n*seed+12345n)%2147483648n;return seed%9n-4n};
let A=[],evals=[];
for(let n=0;n<120;n++){let u=[rnd(),rnd(),rnd()],v=[rnd(),rnd(),rnd()];if(u.every((x,i)=>u.every((y,j)=>x*v[j]===y*v[i])))continue;let X=mk(u,v);if(det(X)!==0n)throw Error("rank2 determinant");let t=tr(X),z=[3n*X[0][0]-t,3n*X[1][1]-t,3n*X[0][1]/2n,X[0][2],X[1][2]]; // last two X entries include factor3 from h
evals.push(mon.map(([i,j,k])=>z[i]*z[j]*z[k]));A.push({X,u,v});}
const P=1009n,mod=x=>(x%P+P)%P,inv=x=>{let y=1n,e=P-2n;while(e){if(e&1n)y=mod(y*x);x=mod(x*x);e>>=1n}return y};
let M=evals.map(r=>r.map(mod)),rank=0;for(let j=0;j<35;j++){let k=M.findIndex((r,i)=>i>=rank&&r[j]);if(k<0)continue;[M[k],M[rank]]=[M[rank],M[k]];let a=inv(M[rank][j]);M[rank]=M[rank].map(x=>mod(x*a));for(let i=rank+1;i<M.length;i++){let b=M[i][j];if(b)M[i]=M[i].map((x,k)=>mod(x-b*M[rank][k]))}rank++}if(rank!==35)throw Error("cubic rank "+rank);
const sq={"1/1":[q(1n)],"1/2":[q(1n,2n),q(1n,2n)],"1/3":[q(1n,3n),q(1n,3n),q(1n,3n)],"2/1":[q(1n),q(1n)],"3/1":[q(1n),q(1n),q(1n)],"2/3":[q(2n,3n),q(1n,3n),q(1n,3n)],"3/2":[q(1n),q(1n,2n),q(1n,2n)]};
let R=[],G=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++){let g=q(h[i],h[j]);G.push(g);let S=sq[g.join("/")];if(!eq(sum(S.map(x=>mul(x,x))),g))throw Error("metric squares");for(let x of S)R.push({i,j,x});}
const lift=X=>R.map(a=>R.map(b=>a.j===b.j?mul(mul(a.x,b.x),mul(q(X[a.i][b.i]),q(h[b.j],h[b.i]))):q(0n)));
const L=A.slice(0,12).map(a=>({...a,B:lift(a.X)}));
let checks=0;for(let {X,B,u,v} of L){for(let i=0;i<R.length;i++)for(let j=0;j<R.length;j++){
 let a=R[i],b=R[j];let expected=a.j===b.j?mul(mul(a.x,b.x),q(h[a.j]*(u[a.i]*u[b.i]+v[a.i]*v[b.i]))):q(0n);
 if(!eq(B[i][j],expected)||!eq(B[i][j],B[j][i]))throw Error("PSD reconstruction");checks++}
 for(let {X:Y,B:C} of L){let gram=sum(B.flatMap((r,i)=>r.map((x,j)=>mul(x,C[j][i]))));if(!eq(gram,q(3n*trprod(X,Y))))throw Error("Gram");checks++}}
console.log("PASS",rank,evals.length,R.length,3*R.length,checks);
