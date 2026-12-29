// Exact full fourth-frame obstruction and boundary profiles in Q(sqrt2,sqrt3).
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

const det2=(a,b)=>fs(fm(a[0],b[1]),fm(a[1],b[0]));
const cross=(a,b)=>[fs(fm(a[1],b[2]),fm(a[2],b[1])),fs(fm(a[2],b[0]),fm(a[0],b[2])),fs(fm(a[0],b[1]),fm(a[1],b[0]))];
function fd(a,b){if(a.slice(1).some(x=>!qe(x,Q(0)))||b.slice(1).some(x=>!qe(x,Q(0))))throw Error("rational inverse only");return F(a[0][0]*b[0][1],a[0][1]*b[0][0])}
const cdet=(z,w)=>crm(crcj(z),w)[1],cdot=(z,w)=>crm(crcj(z),w)[0];
const cabs2=a=>fa(sq(a[0]),sq(a[1]));
let checks=0;function ck(h,l){if(!h)throw Error(l);checks++}
let realFrames=0,orientedAreas=0,fourierPairs=0,rotationPairs=0,lineMasses=0,boundaries=0;
function testFrame(x,a,b){
 if(x.some(v=>qe(v[0],Q(0))))return;
 // Column sign changes make first row strictly positive.
 for(let j=0;j<3;j++)if(sign3(x[j])<0){x[j]=fn(x[j]);a[j]=fn(a[j]);b[j]=fn(b[j])}
 for(const u of [x,a,b])ck(fe(qdot(u,u),f1),"real frame norm");
 ck(fe(qdot(x,a),f0)&&fe(qdot(x,b),f0)&&fe(qdot(a,b),f0),"real frame orthogonality");
 const L=[x.map((z,j)=>fm(z,a[j])),x.map((z,j)=>fn(fm(z,b[j])))],
 R=[a.map((z,j)=>fm(F(1,2),fs(sq(z),sq(b[j])))),a.map((z,j)=>fm(z,b[j]))];
 const cl=cross(L[0],L[1]),crr=cross(R[0],R[1]),xp=x.reduce(fm,f1),sigma=qdot(cross(a,b),x);
 ck(fe(sq(sigma),f1),"orientation sign");
 for(let j=0;j<3;j++){ck(fe(cl[j],fn(fm(sigma,xp))),"literal L area");ck(fe(crr[j],fm(F(1,2),cl[j])),"literal R half area");orientedAreas++}
 const D=det2(R[0].slice(0,2),R[1].slice(0,2));ck(!fe(D,f0),"R invertible");
 const T=L.map(l=>[fd(det2(l.slice(0,2),R[1].slice(0,2)),D),fd(det2(R[0].slice(0,2),l.slice(0,2)),D)]);
 ck(fe(det2(T[0],T[1]),F(2)),"det T positive two");
 for(let k=0;k<2;k++)for(let j=0;j<3;j++)ck(fe(fa(fm(R[0][j],T[k][0]),fm(R[1][j],T[k][1])),L[k][j]),"actual T action");
 const alpha=[fm(F(1,2),fa(T[0][0],T[1][1])),fm(F(1,2),fs(T[0][1],T[1][0]))],
 beta=[fm(F(1,2),fs(T[0][0],T[1][1])),fm(F(1,2),fa(T[0][1],T[1][0]))];
 ck(fe(fs(cabs2(alpha),cabs2(beta)),F(2)),"complex-linear determinant");
 for(const kappa of [[F(3,7),F(2,5)],[F(-1,3),F(4,7)]]){
   const U=Array.from({length:3},(_,i)=>crm(kappa,cp(-i))), V=Array.from({length:3},(_,i)=>crc(crm(crm(alpha,kappa),cp(i)),crm(crm(beta,crcj(kappa)),cp(-i))));
   ck(cre(U.reduce(crc,c0),c0),"DFT zero mean");
   ck(cre(U.map((u,i)=>crm(cp(-i),u)).reduce(crc,c0),c0),"DFT zero second mode");
   for(let i=0;i<3;i++)for(let j=0;j<i;j++){
     const q=[...U[i],...V[i]],r=[...U[j],...V[j]],actual=qmul(q,qc(r))[1];
     ck(fe(actual,fn(fm(cabs2(kappa),cp(j-i)[1]))),"exact nonzero vertical obstruction");
     ck(!fe(actual,f0),"contradiction to horizontal relative product");fourierPairs++;
   }
 }
 const U=[[F(3,7),F(2,5)],[F(1,2),F(-2,7)],[F(4,9),F(1,3)]];
 for(let i=0;i<3;i++)for(let j=0;j<i;j++){
   let r=crm(cp(-i),U[i]),s=crm(cp(-j),U[j]),rr=crc(crm(alpha,r),crm(beta,crcj(r))),ss=crc(crm(alpha,s),crm(beta,crcj(s)));
   ck(fe(cdet(rr,ss),fm(F(2),cdet(r,s))),"det T on rotated pair");
   ck(fe(cdet(r,s),fa(fm(cp(i-j)[0],cdet(U[i],U[j])),fm(cp(i-j)[1],cdot(U[i],U[j])))),"exact rotation determinant identity");rotationPairs++;
 }
 realFrames++;
}
for(let r=1;r<=5;r++)for(let s=-2;s<=2;s++)for(let t=-2;t<=2;t++)for(let u=-2;u<=2;u++){
 const n=r*r+s*s+t*t+u*u;
 testFrame([F(r*r+s*s-t*t-u*u,n),F(2*(s*t-r*u),n),F(2*(s*u+r*t),n)],
 [F(2*(s*t+r*u),n),F(r*r-s*s+t*t-u*u,n),F(2*(t*u-r*s),n)],
 [F(2*(s*u-r*t),n),F(2*(t*u+r*s),n),F(r*r-s*s-t*t+u*u,n)]);
}
const r3=F(1,3,2),r6=F(1,3,3),r2=F(1,2,1),qi=[f0,f1,f0,f0],qJ=[f0,f0,f1,f0],qK=[f0,f0,f0,f1],q1=qreal(f1);
function prior(P){
 const out=[];
 for(let i=0;i<3;i++){
  const f=[qreal(r3),qscale(cquat(cp(i)),r6),q0],
  s=[qscale(cquat(cp(-i)),fn(r6)),qreal(r3),q0],w=[q0,q0,hquat(P[i])];
  out.push([f,s.map((a,j)=>qscale(qa4(a,w[j]),r2)),s.map((a,j)=>qscale(qa4(a,qscale(w[j],F(-1))),r2))]);
 }
 return out;
}
const inner=(a,b)=>a.map((x,i)=>qmul(qc(x),b[i])).reduce(qa4,q0);
function verifyBoundary(P,D,expected){
 const V=prior(P);
 for(let i=0;i<3;i++)for(let a=0;a<3;a++)for(let j=0;j<3;j++)for(let b=0;b<3;b++){ck(fe(qnorm(inner(V[i][a],V[j][b])),i===j?(a===b?f1:f0):F(1,3)),"literal prior quaternion mass");lineMasses++}
 for(let a=0;a<3;a++)for(let b=0;b<3;b++){ck(fe(qnorm(inner(D[a],D[b])),a===b?f1:f0),"literal fourth quaternion unitary");lineMasses++}
 for(let i=0;i<3;i++)for(let a=0;a<3;a++)for(let b=0;b<3;b++){ck(fe(qnorm(inner(V[i][a],D[b])),F(1,3)),"literal mass-only fourth");lineMasses++}
 for(let j=0;j<3;j++)ck(fe(qnorm(D[j][2]),expected[j]),"literal boundary mass profile");
 boundaries++;
}
const twoBoundary=[[q1,q0,q0],[q0,qreal(r2),qscale(qi,r2)],[q0,qreal(r2),qscale(qi,fn(r2))]];
for(const P of [[c1,[f0,f1],[F(3,5),F(4,5)]],[c1,c1,[f0,f1]],[c1,c1,c1]])verifyBoundary(P,twoBoundary,[f0,F(1,2),F(1,2)]);
function oneBoundary(P,Y,Z,t,u){
 const Y3=q1,Z3=qscale(qmul(qmul(Z,qc(Y)),Y3),F(-1));
 const d1=[qreal(t),qscale(Y,fm(u,r2)),qscale(Z,fm(u,r2))],
 d2=[qreal(u),qscale(Y,fn(fm(t,r2))),qscale(Z,fn(fm(t,r2)))],
 d3=[q0,qscale(Y3,r2),qscale(Z3,r2)];
 verifyBoundary(P,[d1,d2,d3],[fm(F(1,2),sq(u)),fm(F(1,2),sq(t)),F(1,2)]);
}
for(const [t,u] of [[F(3,5),F(4,5)],[F(5,13),F(12,13)],[F(8,17),F(15,17)]]){
 oneBoundary([c1,c1,c1],qJ,qK,t,u);
 const Y=qmul(cquat(omega),qJ),Z=qmul(qi,Y);
 oneBoundary([c1,c1,[f0,f1]],Y,Z,t,u);
}
console.log(JSON.stringify({checks,realFrames,orientedAreas,fourierPairs,rotationPairs,boundaries,lineMasses}));
