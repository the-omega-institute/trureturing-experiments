'use strict';
const assert=b=>{if(!b)throw Error('assertion')},abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
const F=(a,b=1n)=>{assert(b!==0n);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),div=(x,y)=>F(x[0]*y[1],x[1]*y[0]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],sq=x=>mul(x,x);
const S=x=>x.reduce(add,F(0n)),dot=(a,b)=>S(a.map((x,i)=>mul(x,b[i]))),tr=a=>a[0].map((_,i)=>a.map(r=>r[i])),mm=(a,b)=>a.map(r=>tr(b).map(c=>dot(r,c)));
const ID=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>F(i===j?1n:0n)));
const M=a=>a.map(r=>r.map(x=>F(BigInt(x))));
const sc=(a,t)=>a.map(r=>r.map(x=>mul(x,t))),plus=(a,b)=>a.map((r,i)=>r.map((x,j)=>add(x,b[i][j]))),P=n=>n.map(x=>n.map(y=>mul(x,y)));
const join=(a,b)=>a.map((r,i)=>r.concat(b[i])),vert=(a,b)=>a.concat(b),block=(a,b,c,d)=>vert(join(a,b),join(c,d));
let count={dual:0,kernel:0,projection:0,sphere:0,isotropy:0,norm:0,psd:0,gram:0,branch:0};
const same=(a,b)=>{assert(a.length===b.length&&a[0].length===b[0].length);for(let i=0;i<a.length;i++)for(let j=0;j<a[0].length;j++)assert(eq(a[i][j],b[i][j]));};
const zmat=(r,c)=>Array.from({length:r},()=>Array(c).fill(F(0n)));
function PSD(A){
 A=A.map(r=>r.slice());let rank=0;
 while(A.length){let p=A[0][0];assert(p[0]>=0n);
  if(p[0]===0n){assert(A[0].every(x=>x[0]===0n));A=A.slice(1).map(r=>r.slice(1));continue}
  A=A.slice(1).map((r,i)=>r.slice(1).map((x,j)=>sub(x,div(mul(r[0],A[0][j+1]),p))));rank++;
 }count.psd++;return rank;
}
const n=[F(1n,3n),F(2n,3n),F(2n,3n)],p=n.map(sq),Q=plus(ID(3),sc(P(n),F(-1n)));
const m=[F(-2n),F(1n),F(0n)],Pu=sc(P(m),F(1n,5n)),Pv=plus(Q,sc(Pu,F(-1n)));
same(mm(Pu,Pu),Pu);same(mm(Pv,Pv),Pv);same(mm(Pu,Pv),zmat(3,3));
const T=Pu.map((_,i)=>[Pu[i][i],Pv[i][i]]);
for(let i=0;i<3;i++)for(let j=0;j<3;j++){assert(dot(T[i],T[j])[0]>0n);count.dual++;}
assert(eq(S(T.map(r=>r[0])),F(1n))&&eq(S(T.map(r=>r[1])),F(1n)));count.projection+=2;
for(let i=0;i<3;i++){assert(eq(add(T[i][0],T[i][1]),sub(F(1n),p[i])));count.projection++}
for(const pair of [[2n,3n],[3n,2n]]){
 const X=plus(sc(Pu,F(pair[0])),sc(Pv,F(pair[1])));assert(PSD(X)===2);for(const r of X){assert(dot(r,n)[0]===0n);count.kernel++}
}
// D0 nonzero, literal group span2 and secondary aggregate with x12!=0.
const Xs=plus(Q,sc(Pu,F(1n,2n))),v=[F(2n,3n),F(4n,3n),F(-5n,3n)];
assert(dot(v,n)[0]===0n&&dot(v,m)[0]===0n);
const Tcross=plus(m.map(a=>v.map(b=>mul(a,b))),v.map(a=>m.map(b=>mul(a,b))));
const labs=[plus(Xs,sc(Tcross,F(1n,100n))),plus(Xs,sc(Tcross,F(-1n,100n)))];
for(const X of labs){assert(PSD(X)===2);for(const r of X){assert(dot(r,n)[0]===0n);count.kernel++}}
const R=labs.map(X=>[X[0][2],X[1][2]]),dr=sub(mul(R[0][0],R[1][1]),mul(R[0][1],R[1][0]));assert(dr[0]!==0n);
const invR=sc([[R[1][1],neg(R[0][1])],[neg(R[1][0]),R[0][0]]],div(F(1n),dr));
const dual=values=>mm(invR,values.map(x=>[x])).map(r=>r[0]);
const alpha=dual(labs.map(X=>X[0][0])),beta=dual(labs.map(X=>X[1][1])),gamma=dual(labs.map(X=>X[2][2])),delta=dual(labs.map(X=>X[0][1]));
const aa=dot(alpha,gamma),bb=dot(beta,gamma),dd=dot(delta,gamma),r=div(n[1],n[0]);
assert(aa[0]>0n&&bb[0]>0n&&dd[0]!==0n);
assert(eq(add(aa,mul(dd,r)),F(1n))&&eq(add(bb,div(dd,r)),F(1n)));
assert(eq(div(F(1n),add(F(1n),dot(gamma,gamma))),p[2]));
assert(eq(mul(sub(F(1n),aa),sub(F(1n),bb)),sq(dd)));count.dual+=4;
// Zero-coordinate n=(0,1,2), support e1 and u=(0,-2,1).
const e1=[F(1n),F(0n),F(0n)],u=[F(0n),F(-2n),F(1n)],A0=P(e1),B0=P(u),J0=plus(e1.map(a=>u.map(b=>mul(a,b))),u.map(a=>e1.map(b=>mul(a,b))));
for(const b of [F(1n),F(-1n)]){
 let Y=plus(plus(sc(A0,F(3n)),sc(B0,F(2n))),sc(J0,b));assert(PSD(Y)===2);for(const row of Y){assert(dot(row,[F(0n),F(1n),F(2n)])[0]===0n);count.kernel++}
 assert(eq(sq(Y[0][2]),mul(F(1n,4n),sq(Y[0][1]))));assert(eq(sq(Y[1][2]),mul(F(1n,4n),sq(Y[1][1]))));count.dual+=2;
}
const I=ID(4),G=M([[0,0,-1,0],[0,0,0,-1],[1,0,0,0],[0,1,0,0]]),Z=zmat(4,4);
function norm(M0,q){same(mm(tr(M0),M0),sc(I,q));count.norm+=16;}
function build(A,B,q,C,U,R0,a,c,edgeT,edgeQ){
 const K=block(sc(I,A),C,tr(C),sc(I,B)),k2=sub(q,mul(A,B));assert(k2[0]>0n);
 norm(C,q);same(mm(K,K),plus(sc(K,add(A,B)),sc(ID(8),k2)));count.sphere++;
 const W=vert(I,U),U0=mm(W,R0),ac=mul(a,c),U1=sc(mm(K,U0),div(F(1n),a));
 same(mm(tr(U0),U0),sc(I,ac));same(mm(tr(U0),mm(K,U0)),Z);count.isotropy+=32;
 const v=div(mul(k2,c),a);
 same(mm(tr(U1),U1),sc(I,v));same(mm(tr(U0),U1),Z);count.norm+=32;
 let panels=[],records=[];
 for(const [d1,d2,d3,e] of [[3n,3n,0n,1n],[3n,3n,0n,-1n],[0n,3n,3n,0n],[3n,0n,3n,0n]]){
  const top=block(sc(I,F(d1)),sc(edgeT,F(e)),sc(tr(edgeT),F(e)),sc(I,F(d2)));
  const Y=block(top,zmat(8,4),zmat(4,8),sc(I,F(d3)));
  assert(PSD(Y)===8);panels.push(Y);records.push({diag:[F(d1),F(d2),F(d3)],edge:F(e),g:F(0n),h:F(0n)});
 }
 const zCoeff=q[0]===0n?F(0n):F(1n);
 const norm1=S([sq(A),sq(B),mul(F(2n),q),mul(F(2n),v)]);
 for(const h of [F(1n),F(-1n)]){
  const g=F(10n);
  assert(sub(sq(mul(g,a)),mul(sq(h),norm1))[0]>0n);
  const top=plus(sc(ID(8),mul(g,a)),sc(K,h)),V=plus(sc(U0,g),sc(U1,h));
  const Y=block(top,V,tr(V),sc(I,mul(g,c)));
  const ker=vert(sc(U0,neg(div(F(1n),a))),I);same(mm(Y,ker),zmat(12,4));count.kernel+=48;assert(PSD(Y)===8);
  panels.push(Y);records.push({diag:[add(mul(g,a),mul(h,A)),add(mul(g,a),mul(h,B)),mul(g,c)],edge:mul(h,zCoeff),g,h});
 }
 for(let i=0;i<panels.length;i++)for(let j=0;j<panels.length;j++){
  const x=records[i],y=records[j];
  const diagonal=dot(x.diag,y.diag);
  const edge=mul(F(2n),mul(edgeQ,mul(x.edge,y.edge)));
  const residual=mul(F(2n),add(mul(ac,mul(x.g,y.g)),mul(v,mul(x.h,y.h))));
  const expected=S([diagonal,edge,residual]);
  assert(eq(S(mm(panels[i],panels[j]).map((r,k)=>r[k])),mul(F(4n),expected)));count.gram++;
 }
 count.branch++;
}
const C=plus(I,G),V=sc(plus(sc(I,F(-1n)),G),F(1n,2n)),U=mm(tr(C),V);
norm(plus(V,I),F(1n,2n));
build(F(1n),F(1n),F(2n),C,U,C,F(2n),F(2n),C,F(2n));
build(F(2n),F(0n),F(1n),I,sc(I,F(-1n)),C,F(2n),F(2n),I,F(1n));
build(F(1n),F(-2n),F(0n),Z,sc(C,F(1n,2n)),I,F(3n),F(1n,2n),C,F(2n));
console.log('PASS',count);
