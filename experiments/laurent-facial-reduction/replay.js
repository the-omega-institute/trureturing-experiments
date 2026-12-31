const q=(a,b=0)=>[BigInt(a),BigInt(b)], zero=q(0), one=q(1),t=q(0,1);
const add=(x,y)=>[x[0]+y[0],x[1]+y[1]],neg=x=>[-x[0],-x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>[x[0]*y[0]+5n*x[1]*y[1],x[0]*y[1]+x[1]*y[0]],eq=(x,y)=>x.every((v,i)=>v===y[i]),is0=x=>eq(x,zero);
const D=[[1,0,0],[0,1,1],[1,0,0],[0,-1,0],[1,0,0],[0,0,-1]];
const C=Array.from({length:6},(_,i)=>[...Array.from({length:6},(_,j)=>q(i===j?1:0)),...D[i].map(x=>q(x))]);
const U=[neg(t),one,zero,zero,zero,zero],V=[zero,zero,q(2),q(2),neg(add(one,t)),neg(add(one,t))];
const R=Array.from({length:9},(_,i)=>Array.from({length:3},(_,j)=>q(i<6?-D[i][j]:(i-6===j?1:0))));
const N=R.map((r,i)=>[...r,U[i]||zero,V[i]||zero]);
const tr=A=>A[0].map((_,j)=>A.map(r=>r[j])),mm=(A,B)=>A.map(r=>tr(B).map(c=>r.reduce((s,x,i)=>add(s,mul(x,c[i])),zero)));
const B0=[[1,0,0,0,0,0],[0,5,0,0,0,0],[0,0,3,-2,1,1],[0,0,-2,3,1,1],[0,0,1,1,3,-4],[0,0,1,1,-4,3]].map(r=>r.map(x=>q(x)));
const J=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>q(j===(i^1)?1:0)));
const B=B0.map((r,i)=>r.map((x,j)=>add(x,mul(t,J[i][j]))));
const G=mm(mm(tr(C),B),C);
if(!mm(G,N).flat().every(is0))throw Error("N not kernel");
const miss=[[0,1],[0,7],[0,8],[1,6],[2,3],[2,7],[3,6],[4,5],[4,8],[5,6]];
const cols=[[0,1],[0,2],[0,3],[0,4],[1,3],[1,4],[2,3],[2,4],[3,3],[4,4]], omitted=[[0,0],[1,1],[1,2],[2,2],[3,4]];
const coeff=([i,j],[k,l])=>add(mul(N[i][k],N[j][l]),k===l?zero:mul(N[i][l],N[j][k]));
const M=miss.map(ij=>cols.map(kl=>coeff(ij,kl)));
if(!miss.every(ij=>omitted.every(kl=>is0(coeff(ij,kl)))))throw Error("omitted coefficient");
const memo=new Map();function det(A,mask=(1<<A.length)-1){if(!mask)return one; if(memo.has(mask))return memo.get(mask);const i=A.length-mask.toString(2).replaceAll("0","").length;let sum=zero,sgn=1;for(let j=0;j<A.length;j++)if(mask>>j&1){if(!is0(A[i][j])){const v=mul(A[i][j],det(A,mask^(1<<j)));sum=add(sum,sgn===1?v:neg(v));}sgn=-sgn;}memo.set(mask,sum);return sum;}
const d=det(M);if(!eq(d,q(-1200,-560)))throw Error("det mismatch "+d);
const quad=(a,A)=>mm(mm([a],A),tr([a]))[0][0];
if(!eq(quad(U,B0),q(10))||!eq(quad(U,J),q(0,-2))||!eq(quad(V,B0),q(-20,-20))||!eq(quad(V,J),q(20,4)))throw Error("quad");
if(!eq(mul(quad(U,B0),q(20,4)),neg(mul(quad(V,B0),q(0,2))))||!eq(mul(quad(U,J),q(20,4)),neg(mul(quad(V,J),q(0,2)))))throw Error("trace cancellation");
const W=mm(R,tr(R));if(!miss.every(([i,j])=>is0(W[i][j])))throw Error("support");
let diag=G.map((r,i)=>r[i]);const edm=Array.from({length:10},(_,i)=>Array.from({length:10},(_,j)=>i===0?(j===0?zero:diag[j-1]):j===0?diag[i-1]:sub(add(diag[i-1],diag[j-1]),mul(q(2),G[i-1][j-1]))));
const lit=[[1,5,3,3,3,3,9,8,8],[null,4,4,4,4,8,null,null],[8,8,8,8,null,3,3],[null,4,4,4,null,13],[4,4,null,17,13],[null,4,13,null],[null,13,17],[15,11],[4]];
let k=0,m=0;for(let i=0;i<9;i++)for(let j=i+1;j<10;j++){const z=lit[i][j-i-1];if(z===null){if(edm[i][j][1]===0n)throw Error("not irrational");m++;}else{if(!eq(edm[i][j],q(z)))throw Error("literal edm");k++;}}
const S=Array.from({length:10},(_,i)=>Array.from({length:10},(_,j)=>i&&j?W[i-1][j-1]:i?neg(W[i-1].reduce(add,zero)):j?neg(W[j-1].reduce(add,zero)):W.flat().reduce(add,zero)));
if(!S.map(r=>r.reduce(add,zero)).every(is0))throw Error("stress balances");
const G10=Array.from({length:10},(_,i)=>Array.from({length:10},(_,j)=>i&&j?G[i-1][j-1]:zero));
if(!mm(S,G10).flat().every(is0))throw Error("stress equilibrium");
console.log("PASS determinant",d.map(String),"kernel 45 entries; omitted 50 zeros; rank2 cancellation; stress; integer edges",k,"irrational free",m);

// Explicit 9x9 supported lift of scaled rank2 second step; avoid division
// by representing 2W2 (offdiagonal functional coefficients directly).
const W2=Array.from({length:9},()=>Array.from({length:9},()=>zero));
const diagTerm=(i,c)=>{W2[i][i]=add(W2[i][i],mul(q(2),c))};
const edgeTerm=(i,j,c)=>{W2[i][j]=add(W2[i][j],c);W2[j][i]=add(W2[j][i],c)};
const L=q(20,4),la=q(8),mu=q(12,4);
diagTerm(0,q(10,10));diagTerm(1,q(2,2));diagTerm(2,q(4));diagTerm(3,q(4));diagTerm(4,q(6,2));diagTerm(5,q(6,2));
for(const [i,j] of [[2,4],[2,5],[3,4],[3,5]])edgeTerm(i,j,q(-4,-4));
edgeTerm(6,7,neg(la));edgeTerm(6,8,neg(mu));edgeTerm(1,2,L);edgeTerm(1,4,L);edgeTerm(0,3,neg(la));edgeTerm(3,4,neg(la));edgeTerm(0,5,neg(mu));edgeTerm(2,5,neg(mu));
if(!miss.every(([i,j])=>is0(W2[i][j])))throw Error("second-step mask");
const target=U.map((u,i)=>U.map((w,j)=>mul(q(2),add(mul(q(2,2),mul(u,w)),mul(V[i],V[j])))));
const compress=mm(mm(C,W2),tr(C));
if(!compress.every((r,i)=>r.every((v,j)=>eq(v,target[i][j]))))throw Error("second-step lift");
let pairing=zero;
for(let i=0;i<9;i++)for(let j=0;j<9;j++)pairing=add(pairing,mul(W2[i][j],G[i][j]));
if(!is0(pairing))throw Error("second-step affine pairing");
console.log("PASS explicit second-step supported lift, 36 compression entries, trace zero");
