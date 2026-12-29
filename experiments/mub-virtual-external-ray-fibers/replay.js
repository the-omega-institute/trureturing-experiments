// Exact virtual-coordinate rank-fiber replay in Q(sqrt2,sqrt3).
"use strict";
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}if(!d)throw Error("zero denominator");const g=gcd(n,d);return[n/g,d/g]}
const qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qn=a=>Q(-a[0],a[1]),qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qe=(a,b)=>a[0]===b[0]&&a[1]===b[1],ql=(a,b)=>a[0]*b[1]<b[0]*a[1];
const primes=[2n,3n],zeros=()=>Array.from({length:4},()=>Q(0));function F(n,d=1,mask=0){const a=zeros();a[mask]=Q(n,d);return a}
const fa=(a,b)=>a.map((x,i)=>qa(x,b[i])),fn=a=>a.map(qn),fs=(a,b)=>fa(a,fn(b)),fe=(a,b)=>a.every((x,i)=>qe(x,b[i]));
function fm(a,b){let c=zeros();for(let i=0;i<4;i++)for(let j=0;j<4;j++){let z=1n;for(let h=0;h<2;h++)if((i&j)&(1<<h))z*=primes[h];c[i^j]=qa(c[i^j],qm(qm(a[i],b[j]),Q(z)))}return c}
const sq=a=>fm(a,a),f0=F(0),f1=F(1),sum=a=>a.reduce(fa,f0),sgnQ=x=>x[0]<0n?-1:x[0]>0n?1:0;
function sign3(a){if(!qe(a[1],Q(0))||!qe(a[3],Q(0)))throw Error("unexpected sqrt2 sign");let x=sgnQ(a[0]),y=sgnQ(a[2]);if(!x)return y;if(!y||x===y)return x;let A=qm(a[0],a[0]),B=qm(Q(3),qm(a[2],a[2]));return qe(A,B)?0:ql(A,B)?y:x}
const crc=(a,b)=>[fa(a[0],b[0]),fa(a[1],b[1])],crn=a=>a.map(fn),crs=(a,b)=>crc(a,crn(b)),crcj=a=>[a[0],fn(a[1])];
const crm=(a,b)=>[fs(fm(a[0],b[0]),fm(a[1],b[1])),fa(fm(a[0],b[1]),fm(a[1],b[0]))],cre=(a,b)=>fe(a[0],b[0])&&fe(a[1],b[1]);
const c0=[f0,f0],c1=[f1,f0],ci=[f0,f1],omega=[F(-1,2),F(1,2,2)],cp=(i)=>i%3===0?c1:i%3===1||i%3===-2?omega:crm(omega,omega);
const cr=a=>[a,f0],qreal=a=>[a,f0,f0,f0],qc=a=>[a[0],fn(a[1]),fn(a[2]),fn(a[3])],qscale=(q,s)=>q.map(x=>fm(x,s)),qa4=(a,b)=>a.map((x,i)=>fa(x,b[i]));
function qmul(a,b){const [r,x,y,z]=a,[R,X,Y,Z]=b;return [
 fs(fm(r,R),sum([fm(x,X),fm(y,Y),fm(z,Z)])),
 fa(fa(fm(r,X),fm(x,R)),fs(fm(y,Z),fm(z,Y))),
 fa(fa(fm(r,Y),fm(y,R)),fs(fm(z,X),fm(x,Z))),
 fa(fa(fm(r,Z),fm(z,R)),fs(fm(x,Y),fm(y,X)))
]}
const qdot=(a,b)=>sum(a.map((x,i)=>fm(x,b[i]))),qnorm=a=>qdot(a,a),q0=qreal(f0);
const cquat=([x,y])=>[x,y,f0,f0],hquat=([x,y])=>[x,f0,y,f0];
function rows(P,k,phi){return P.map((p,i)=>qmul(hquat(p),[...crn(cp(i)),...crm(cr(k),phi)]))}
function gram(R){return R.map(a=>R.map(b=>qdot(a,b)))}
function det(G){const a=G[0][0],b=G[1][1],c=G[2][2],x=G[0][1],y=G[0][2],z=G[1][2];return fs(fa(fm(fm(a,b),c),fm(F(2),fm(fm(x,y),z))),sum([fm(a,sq(z)),fm(b,sq(y)),fm(c,sq(x))]))}
let checks=0;function ck(h,l){if(!h)throw Error(l);checks++}
const phases=[c1,[f0,f1],[F(-1),f0],[f0,F(-1)],[F(3,5),F(4,5)],[F(-3,5),F(4,5)],[F(4,5),F(-3,5)]];
let pairPanels=0,rankThree=0,rankTwo=0,constructed=0;
for(const p1 of phases)for(const p2 of phases)for(const k of [F(1,4),F(1,2),F(1),F(2)])for(const phi of phases){
 const R=rows([c1,p1,p2],k,phi),G=gram(R);
 for(let i=0;i<3;i++){ck(fe(G[i][i],fa(f1,sq(k))),"row mass");for(let j=0;j<i;j++){ck(sign3(fs(fs(fm(G[i][i],G[j][j]),sq(G[i][j])),F(3,4)))>=0,"uniform pair wedge");pairPanels++}}
 const D=det(G);ck(sign3(D)>=0,"Gram PSD");if(fe(D,f0))rankTwo++;else rankThree++;
}
for(const k of [F(1,10),F(1,4),F(1,2),F(1),F(3,2),F(2)])for(const phi of phases){
 const P=Array.from({length:3},(_,i)=>[f1,fm(F(2),fm(k,crm(phi,cp(i))[0]))]); // lambda_i times actual unit auxiliary phase
 const R=rows(P,k,phi),G=gram(R),V=Array.from({length:3},(_,r)=>P.map((p,i)=>crm(p,cp(r*i))).reduce(crc,c0));
 ck(cre(V[0],cr(F(3))),"rank2 V0");
 ck(cre(V[1],crm(crm(ci,cr(fm(F(3),k))),crcj(phi))),"rank2 V1");
 ck(cre(V[2],crm(crm(ci,cr(fm(F(3),k))),phi)),"rank2 V2");
 ck(R.reduce(qa4,q0).every(x=>fe(x,f0)),"direct quaternion dependence");
 ck(fe(det(G),f0),"rank2 Gram");
 for(let i=0;i<3;i++)for(let j=0;j<i;j++){
  let pi=fa(sq(P[i][0]),sq(P[i][1])),pj=fa(sq(P[j][0]),sq(P[j][1]));
  ck(sign3(fs(fs(fm(G[i][i],G[j][j]),sq(G[i][j])),fm(F(3,4),fm(pi,pj))))>=0,"weighted pair wedge");
 }
 constructed++;
}
const P=[c1,c1,[f0,f1]],k=F(1,2,1),phi=omega;
ck(fe(det(gram(rows(P,k,phi))),f0),"two-equal-phase rank2 example");
ck(fe(sq(k),F(1,2)),"example k²");
// Check literal three quaternionic bases in the mass-only example.
const f=[],v=[];
const r3=F(1,3,2),r6=F(1,3,3),r2=F(1,2,1);
for(let i=0;i<3;i++){
 const f_i=[qreal(r3),qscale(cquat(cp(i)),r6),q0],
 s_i=[qscale(cquat(cp(-i)),fn(r6)),qreal(r3),q0],
 w_i=[q0,q0,hquat(P[i])];
 f[i]=f_i;
 v[i]=[f_i,s_i.map((a,j)=>qscale(qa4(a,w_i[j]),r2)),s_i.map((a,j)=>qscale(qa4(a,qscale(w_i[j],F(-1))),r2))];
}
const inner=(a,b)=>a.map((x,i)=>qmul(qc(x),b[i])).reduce(qa4,q0);
let lineMasses=0;
for(let i=0;i<3;i++)for(let a=0;a<3;a++)for(let j=0;j<3;j++)for(let b=0;b<3;b++){
 const z=qnorm(inner(v[i][a],v[j][b]));
 ck(fe(z,i===j?(a===b?f1:f0):F(1,3)),"literal mass-only bases");
 lineMasses++;
}
console.log(JSON.stringify({checks,pairPanels,rankThree,rankTwo,constructed,lineMasses}));
