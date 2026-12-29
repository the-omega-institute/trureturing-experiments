// Exact integer/rational controls for the missing-sign Gram chamber proof.
"use strict";
let assertions=0,affinePanels=0,positiveDeficit=0,physicalPanels=0,globalPanels=0;
function ck(b){assertions++;if(!b)throw Error("assertion "+assertions)}
function g(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
function F(n,d=1n){n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let k=g(n,d);return[n/k,d/k]}
function add(a,b){return F(a[0]*b[1]+a[1]*b[0],a[1]*b[1])}
function neg(a){return[-a[0],a[1]]}
function sub(a,b){return add(a,neg(b))}
function mul(a,b){return F(a[0]*b[0],a[1]*b[1])}
function le(a,b){return a[0]*b[1]<=b[0]*a[1]}
function eq(a,b){return le(a,b)&&le(b,a)}
function sum(a){return a.reduce(add,F(0))}
function min(a){return a.reduce((x,y)=>le(x,y)?x:y)}
function dot(a,b){return sum(a.map((x,i)=>mul(x,b[i])))}
function L(w,j){return sub(mul(F(2),w[j]),sum(w))}
const one=F(1),zero=F(0);
let seed=81;
function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
for(let i=0;i<20000;i++){
 let w=Array.from({length:3},()=>F(rand(23)-11,rand(9)+1));
 let v=Array.from({length:3},()=>F(rand(23)-11,rand(9)+1));
 let t=F(rand(9)+1,10),s=sub(one,t);
 let m=w.map((x,j)=>add(mul(s,x),mul(t,v[j])));
 let p=[0,1,2].sort((a,b)=>a-b);let a=rand(3),b=(a+1+rand(2))%3,c=3-a-b;p=[a,b,c];
 let l=L(w,a),h=L(v,c),lm=L(m,b);
 let cross=add(mul(s,w[c]),mul(t,v[a]));
 ck(eq(lm,neg(add(add(mul(s,l),mul(t,h)),mul(F(2),cross)))));
 let bound=min([l,lm,h]);ck(le(add(bound,cross),zero));affinePanels++;
 if(!le(bound,zero)){positiveDeficit++;ck(!le(zero,cross));ck(le(min([w[c],v[a]]),neg(bound)))}
 if(le(zero,w[c])&&le(zero,v[a]))ck(le(bound,zero));
}
function point(a,b){let d=1n+a*a+b*b;return[F(2n*a,d),F(2n*b,d),F(1n-a*a-b*b,d)]}
let p=[];for(let a=-3n;a<=3n;a++)for(let b=-3n;b<=3n;b++)p.push(point(a,b));
for(let i=0;i<10000;i++){
 let X=Array.from({length:3},()=>p[rand(p.length)]),n=p[rand(p.length)];
 ck(eq(dot(n,n),one));let b=X.map(x=>dot(x,n)),S=dot(b,b);
 let Xb=Array.from({length:3},(_,j)=>sum(X.map((x,k)=>mul(x[j],b[k]))));
 ck(eq(dot(n,Xb),S));let q=dot(Xb,Xb),corr=sum([[0,1],[0,2],[1,2]].map(([j,k])=>mul(mul(b[j],b[k]),dot(X[j],X[k]))));
 ck(eq(q,add(S,mul(F(2),corr))));
 ck(le(mul(mul(S,sub(S,one)),F(1,2)),corr));physicalPanels++;
}
for(let i=0;i<5000;i++){
 let S=Array.from({length:4},()=>zero),E=zero;
 for(let j=0;j<4;j++)for(let k=j+1;k<4;k++){
  let x=F(rand(48)+1,50),y=F(x[1]-x[0],x[1]+3n*x[0]);
  let e=sub(add(x,y),F(2,3));
  ck(eq(e,mul(mul(F(3),mul(sub(x,F(1,3)),sub(x,F(1,3)))),F(x[1],x[1]+3n*x[0]))));
  ck(le(zero,e));S[j]=add(S[j],x);S[k]=add(S[k],y);E=add(E,e);
 }
 ck(eq(sum(S),add(F(4),E)));
 ck(le(add(mul(F(1,2),E),mul(F(1,8),mul(E,E))),sum(S.map(s=>mul(F(1,2),mul(s,sub(s,one)))))));globalPanels++;
}
console.log(JSON.stringify({status:"PASS",assertions,affinePanels,positiveDeficit,physicalPanels,globalPanels}));
