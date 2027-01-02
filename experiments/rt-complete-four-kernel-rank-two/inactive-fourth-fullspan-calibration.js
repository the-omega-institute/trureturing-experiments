'use strict';
const assert=b=>{if(!b)throw Error('assertion')},abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
const F=(a,b=1n)=>{assert(b!==0n);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),div=(x,y)=>F(x[0]*y[1],x[1]*y[0]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
const S=x=>x.reduce(add,F(0n)),dot=(a,b)=>S(a.map((x,i)=>mul(x,b[i]))),tr=a=>a[0].map((_,i)=>a.map(r=>r[i])),mm=(a,b)=>a.map(r=>tr(b).map(c=>dot(r,c)));
const det=m=>m.length===0?F(1n):S(m.map((r,i)=>mul(F(i%2?-1n:1n),mul(r[0],det(m.filter((_,j)=>i!==j).map(x=>x.slice(1)))))));
const adj=m=>m.map((_,i)=>m.map((_,j)=>mul(F((i+j)%2?-1n:1n),det(m.filter((_,r)=>r!==j).map(row=>row.filter((_,c)=>c!==i))))));
let count={coef:0,metric:0,reconstruct:0,pSquare:0,psd:0,zero:0};
for(const p of [[F(1n,2n),F(1n,3n),F(1n,6n)],[F(1n,4n),F(1n,4n),F(1n,2n)],[F(2n,7n),F(2n,7n),F(3n,7n)]]){
 const d=F(2n); // all diagonal scales sqrt2
 const A=[[2n,3n,4n],[3n,4n,4n],[2n,4n,5n]].map(row=>row.map((x,i)=>div(F(x),p[i])));
 assert(det(A)[0]!==0n);
 const edges=[[0,1,2],[0,2,1],[1,2,0]];
 const L0=edges.map(([i,j,k])=>p.map((x,r)=>r===k?x:neg(x)));
 // Each L row multiplied by sqrt2/(2 n_i n_j), square d/(4p_i p_j).
 const weight=edges.map(([i,j])=>div(d,mul(F(4n),mul(p[i],p[j]))));
 const R=tr(L0).map((r,i)=>tr(L0).map((s,j)=>S(r.map((x,k)=>mul(weight[k],mul(x,s[k]))))));
 const product=p.reduce(mul,F(1n));
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){
  let expected;
  if(i===j)expected=div(mul(d,mul(p[i],p[i])),mul(F(4n),product));
  else{let k=[0,1,2].find(k=>k!==i&&k!==j);expected=mul(div(d,F(4n)),sub(F(2n),div(F(1n),p[k])))}
  assert(eq(R[i][j],expected));count.coef++;
 }
 const K=mm(mm(A,R),tr(A)),inv=adj(A).map(r=>r.map(x=>div(x,det(A))));
 const rebuilt=mm(mm(inv,K),tr(inv));
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){assert(eq(rebuilt[i][j],R[i][j]));count.reconstruct++}
 const r=p.map((_,i)=>div(mul(F(4n),R[i][i]),d)),prodRecovered=div(F(1n),r.reduce(mul,F(1n)));
 assert(eq(prodRecovered,product));for(let i=0;i<3;i++){assert(eq(mul(r[i],prodRecovered),mul(p[i],p[i])));count.pSquare++}
 // Congruence diag(n) X diag(n)/sqrt2 is exact positive Laplacian, rank two.
 for(const alpha of A){
  const D=alpha.map((x,i)=>mul(x,p[i])),Z=D.map((x,i)=>D.map((y,j)=>i===j?x:div(sub(D[[0,1,2].find(k=>k!==i&&k!==j)],add(x,y)),F(2n))));
  for(let i=0;i<3;i++){assert(eq(S(Z[i]),F(0n)));for(let j=0;j<3;j++)if(i!==j)assert(Z[i][j][0]<0n)}
  assert(det(Z)[0]===0n);count.psd++;
 }
}
const p1=F(2n,3n),p2=F(1n,3n),a=[3n,4n,3n],b=[1n,-1n,2n],c=[4n,4n,5n];
assert(det(a.map((x,i)=>[F(x),F(b[i]),F(c[i])]))[0]!==0n);
const alpha=a.map(x=>F(x,a[0])),q=mul(F(2n*a[0]*a[0]),mul(p1,p2));
const K=a.map((_,i)=>a.map((_,j)=>add(mul(q,mul(alpha[i],alpha[j])),F(5n*b[i]*b[j]))));
const z=[F(4n),F(-3n),F(0n)],Kz=K.map(r=>dot(r,z)),zKz=dot(z,Kz);
assert(dot(alpha,z)[0]===0n&&zKz[0]>0n);
for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 const bb=div(mul(Kz[i],Kz[j]),zKz);
 assert(eq(bb,F(5n*b[i]*b[j])));
 assert(eq(sub(K[i][j],bb),mul(q,mul(alpha[i],alpha[j]))));count.zero++;
}
const ratio=div(q,mul(F(2n*a[0]*a[0]),mul(p2,p2)));assert(eq(ratio,div(p1,p2)));
for(let i=0;i<3;i++){
 // actual support diag a_i sqrt2,c_i sqrt7, offdiag b_i sqrt5
 assert(a[i]>0n&&c[i]>0n&&14n*a[i]**2n*c[i]**2n>25n*b[i]**4n);count.psd++;
 const edge12=mul(F(2n*a[i]*a[i]),mul(p1,p2)),edge13=mul(p2,F(5n*b[i]*b[i])),edge23=mul(p1,F(5n*b[i]*b[i]));
 assert(eq(S([edge12,edge13,edge23]),K[i][i]));count.metric++;
}
console.log('PASS',count);
