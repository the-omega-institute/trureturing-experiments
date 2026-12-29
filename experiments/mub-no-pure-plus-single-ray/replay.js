// Exact replay of pure-plus single-ray obstruction: full multiquadratic quaternion arithmetic.
"use strict";
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}if(!d)throw Error("zero denominator");const g=gcd(n,d);return [n/g,d/g]}
const qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qn=a=>Q(-a[0],a[1]);
const qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qe=(a,b)=>a[0]===b[0]&&a[1]===b[1],ql=(a,b)=>a[0]*b[1]<b[0]*a[1];
const primes=[2n,3n,5n],zero=()=>Array.from({length:8},()=>Q(0));
function F(n,d=1,mask=0){const a=zero();a[mask]=Q(n,d);return a}
const fa=(a,b)=>a.map((v,i)=>qa(v,b[i])),fn=a=>a.map(qn),fs=(a,b)=>fa(a,fn(b)),fe=(a,b)=>a.every((v,i)=>qe(v,b[i]));
function fm(a,b){const r=zero();for(let i=0;i<8;i++)for(let j=0;j<8;j++){let k=1n;for(let bit=0;bit<3;bit++)if((i&j)&(1<<bit))k*=primes[bit];r[i^j]=qa(r[i^j],qm(qm(a[i],b[j]),Q(k)))}return r}
const isq=a=>fm(a,a),f1=F(1),f0=F(0);
const ca=(a,b)=>[fa(a[0],b[0]),fa(a[1],b[1])],cn=a=>[fn(a[0]),fn(a[1])],cs=(a,b)=>ca(a,cn(b)),cc=a=>[a[0],fn(a[1])];
const cm=(a,b)=>[fs(fm(a[0],b[0]),fm(a[1],b[1])),fa(fm(a[0],b[1]),fm(a[1],b[0]))];
const ce=(a,b)=>fe(a[0],b[0])&&fe(a[1],b[1]),cnorm=a=>fa(isq(a[0]),isq(a[1]));
const cp=(a,k)=>{let r=[f1,f0];for(let j=0;j<(k%3+3)%3;j++)r=cm(r,a);return r};
const omega=[F(-1,2),F(1,2,2)],c1=[f1,f0],c0=[f0,f0],cr=a=>[a,f0];
const inner=(u,v)=>u.map((a,i)=>cm(cc(a),v[i])).reduce(ca,c0);
let checks=0;function ck(h,l){if(!h)throw Error(l);checks++}
ck(ce(ca(ca(c1,omega),cp(omega,2)),c0),"omega relation");
ck(fe(cnorm(omega),f1),"omega unit");
const f=[[c1,c0]],s=[null];
for(let i=1;i<=3;i++){f[i]=[cr(F(1,3,2)),cm(cr(F(1,3,3)),cp(omega,i))];s[i]=[cm(cr(F(-1,3,3)),cp(omega,-i)),cr(F(1,3,2))]}
for(let i=0;i<=3;i++){ck(ce(inner(f[i],f[i]),c1),"fixed unit");for(let j=0;j<i;j++)ck(fe(cnorm(inner(f[i],f[j])),F(1,3)),"tetra mass")}
for(let i=1;i<=3;i++){
 ck(ce(inner(s[i],s[i]),c1),"complement unit");ck(ce(inner(f[i],s[i]),c0),"complement orthogonal");
 ck(fe(cnorm(inner(f[0],s[i])),F(2,3)),"root complement mass");
 for(let j=1;j<=3;j++)if(i!==j){
  const C=inner(f[j],s[i]),D=inner(f[0],s[i]);ck(fe(cnorm(C),F(2,3)),"other complement mass");
  const ratio=cm(cr(F(3,2)),cm(C,cc(D)));
  const expected=cm(cr(F(1,3,2)),cs(c1,cp(omega,i-j)));
  ck(ce(ratio,expected),"actual complement ratio");
  ck(ce(cm(ratio,ratio),cn(cp(omega,i-j))),"literal double rotation ±pi/3");
 }
 const j=i%3+1;
 ck(ce(inner(f[i],f[j]),[f0,F(1,3,2)]),"cyclic fixed phase");
 ck(ce(inner(s[i],s[j]),[f0,F(-1,3,2)]),"cyclic complement phase");
 ck(ce(cm(cm(cp(omega,-i),inner(s[i],s[j])),cp(omega,j)),[F(1,2),F(1,6,2)]),"gauge cyclic overlap");
}
const dot=(u,v)=>u.map((x,i)=>fm(x,v[i])).reduce(fa,f0);
const n=[f1,f0,f1],m=[F(-2),f0,f1],np=[F(1,2),F(1,2,2),f1],nm=[F(1,2),F(-1,2,2),f1];
ck(fe(dot(n,[F(-1),f0,f1]),f0),"null axis");
ck(fe(dot(m,np),f0)&&fe(dot(m,nm),f0),"normal to both rotated axes");
ck(fe(dot(m,m),F(5)),"normal norm");
const a=[F(1,2),F(1,30,6)],bb=F(1,15,6); // sqrt15/30, sqrt15/15
ck(fe(cnorm(a),F(4,15))&&fe(isq(bb),F(1,15)),"plus scalar/J mass split");
const r=F(-1,20,5),u=F(1,4,3),t=F(1,5,6);
ck(fe(isq(r),F(1,40))&&fe(isq(u),F(3,8))&&fe(isq(t),F(3,5)),"minus coefficients");
ck(fe(cnorm([r,u]),F(2,5)),"minus scalar mass");
ck(fe(fa(fm(a[0],r),fm(a[1],u)),f0),"scalar orthogonality");
function qmul(a,b){const [r,x,y,z]=a,[R,X,Y,Z]=b;return [
 fs(fm(r,R),fa(fm(x,X),fa(fm(y,Y),fm(z,Z)))),
 fa(fa(fm(r,X),fm(x,R)),fs(fm(y,Z),fm(z,Y))),
 fa(fa(fm(r,Y),fm(y,R)),fs(fm(z,X),fm(x,Z))),
 fa(fa(fm(r,Z),fm(z,R)),fs(fm(x,Y),fm(y,X)))
]}
const signs=[-1,1],B=[];
for(const e of signs)for(const h of signs){const q=[fm(F(e),r),fm(F(e),u),f0,fm(F(h),t)];ck(fe(dot(q,q),f1),"unit minus edge");B.push(q)}
let products=0,large=0,small=0;
for(const x of B)for(const y of B)for(const z of B){const v=qmul(qmul(x,y),z),rsq=isq(v[0]);ck(fe(dot(v,v),f1),"unit cycle");ck(fe(rsq,F(841,4000))||fe(rsq,F(1,160)),"exact minus cycle scalar square");ck(ql(rsq[0],Q(1))&&rsq.slice(1).every(q=>qe(q,Q(0))),"not identity");if(fe(rsq,F(841,4000)))large++;else small++;products++}
console.log(JSON.stringify({checks,products,large,small}));
