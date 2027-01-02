'use strict';
const assert=b=>{if(!b)throw Error('assertion')},abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
const F=(a,b=1n)=>{assert(b!==0n);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),div=(x,y)=>F(x[0]*y[1],x[1]*y[0]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],sq=x=>mul(x,x);
const S=x=>x.reduce(add,F(0n)),dot=(a,b)=>S(a.map((x,i)=>mul(x,b[i]))),P=n=>n.map(x=>n.map(y=>mul(x,y)));
const det=m=>m.length===0?F(1n):S(m.map((r,i)=>mul(F(i%2?-1n:1n),mul(r[0],det(m.filter((_,j)=>i!==j).map(x=>x.slice(1)))))));
const subM=(A,I)=>I.map(i=>I.map(j=>A[i][j]));
const eye=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>F(i===j?1n:0n)));
const plus=(A,B)=>A.map((r,i)=>r.map((x,j)=>add(x,B[i][j]))),scale=(A,t)=>A.map(r=>r.map(x=>mul(x,t)));
let count={psd:0,kernel:0,projection:0,edge:0,rotation:0,strict:0,rational:0};
function rankPSD(A,n){
 for(const r of A){assert(dot(r,n)[0]===0n);count.kernel++}
 const m=[A[0][0],A[1][1],A[2][2],...[[0,1],[0,2],[1,2]].map(I=>det(subM(A,I))),det(A)];
 assert(m.every(x=>x[0]>=0n)&&m.slice(3,6).some(x=>x[0]>0n)&&m[6][0]===0n);count.psd++;
}
const n=[F(1n,3n),F(2n,3n),F(2n,3n)],p=n.map(sq),Q=plus(eye,scale(P(n),F(-1n)));
rankPSD(Q,n);
assert(eq(S(Q.flat().map(sq)),F(2n)));count.projection++;
for(let i=0;i<3;i++){assert(eq(Q[i][i],sub(F(1n),p[i])));count.projection++}
// t=1, add one positive rank1 within plane perpendicular m to n and e3.
const m=[F(-2n),F(1n),F(0n)],X=plus(Q,scale(P(m),F(1n,10n)));
rankPSD(X,n);
const a=X[0][0],b=X[1][1],c=X[2][2],x=X[0][1],y=X[0][2],z=X[1][2];
assert(eq(y,neg(mul(n[0],n[2])))&&eq(z,neg(mul(n[1],n[2]))));count.edge+=2;
let rr=div(add(sq(y),sq(z)),sq(c));assert(eq(div(rr,add(F(1n),rr)),p[2]));count.rational++;
assert(eq(mul(sub(a,p[2]),sub(b,p[2])),sq(x)));assert(eq(div(sq(sub(a,p[2])),sq(x)),div(p[1],p[0])));count.rational+=2;
// w=0 (kernel has n3=0), exact saturated used edge.
const X0=[[4n,-2n,-2n],[-2n,1n,1n],[-2n,1n,3n]].map(r=>r.map(x=>F(x)));
rankPSD(X0,[F(1n),F(2n),F(0n)]);
assert(eq(sq(X0[0][1]),mul(X0[0][0],X0[1][1]))&&eq(div(sq(X0[0][2]),sq(X0[1][2])),F(4n)));count.edge+=2;
// Two independent residuals, w outside their span. v=(? constructed by orthogonal projection via exact Gram).
const w=[F(1n),F(1n),F(1n)],R=[[-1n,-2n,-3n],[-2n,-1n,-4n]].map(r=>r.map(x=>F(x)));
const H=R.map(r=>R.map(s=>dot(r,s))),h=R.map(r=>dot(r,w)),dH=det(H);
assert(dH[0]>0n);
const coeff=[div(sub(mul(H[1][1],h[0]),mul(H[0][1],h[1])),dH),div(sub(mul(H[0][0],h[1]),mul(H[1][0],h[0])),dH)];
const wR=w.map((_,i)=>S(R.map((r,j)=>mul(r[i],coeff[j])))),wp=w.map((x,i)=>sub(x,wR[i]));
assert(dot(wp,wp)[0]>0n);
const v=wR.map((x,i)=>add(neg(x),mul(div(dot(wR,wR),dot(wp,wp)),wp[i])));
assert(dot(v,w)[0]===0n);
const D=w.map((x,i)=>w.map((y,j)=>div(sub(mul(x,v[j]),mul(v[i],y)),dot(w,w))));
for(let i=0;i<3;i++)for(let j=0;j<3;j++)assert(eq(D[i][j],neg(D[j][i])));
for(const r of R){const Dr=D.map(row=>dot(row,r));assert(dot(w,Dr)[0]>0n);count.strict++}
// x12=0, p3=1/2, p1=1/4+sqrt2/16, p2=1/4-sqrt2/16.
// Squared missing entries irrational initially, pair sum1/4 and exact top a=c=1/2.
// Compare exact rational candidate y'^2=21/128,z'^2=11/128 and small rational coordinate controls.
assert(eq(add(F(21n,128n),F(11n,128n)),F(1n,4n)));
for(const rho of [F(1n),F(3n,2n),F(2n)]){
 const a=mul(rho,F(1n,2n)),c=a,yn=mul(sq(rho),F(21n,128n)),zn=mul(sq(rho),F(11n,128n));
 assert(eq(add(yn,zn),mul(a,c)));count.rotation++;
}
// Exact rational orthogonal coordinate-plane rotation on an actual calibrated sample.
const A=[[F(1n,2n),F(0n),F(1n,5n)],[F(0n),F(1n,2n),F(3n,10n)],[F(1n,5n),F(3n,10n),F(13n,50n)]];
assert(eq(add(sq(A[0][2]),sq(A[1][2])),mul(A[0][0],A[2][2])));
const yy=sub(mul(F(3n,5n),A[0][2]),mul(F(4n,5n),A[1][2])),zz=add(mul(F(4n,5n),A[0][2]),mul(F(3n,5n),A[1][2]));
assert(eq(add(sq(yy),sq(zz)),add(sq(A[0][2]),sq(A[1][2]))));count.rotation++;
console.log('PASS',count);
