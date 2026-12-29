// Exact arithmetic for repeated-slot rank-one coefficient and tangent theorem.
const ck=(b,m)=>{if(!b)throw Error(m)};
const z=(a=0,b=0,c=0,d=0)=>[BigInt(a),BigInt(b),BigInt(c),BigInt(d)];
const add=(x,y)=>x.map((v,i)=>v+y[i]), neg=x=>x.map(v=>-v), sub=(x,y)=>add(x,neg(y)), conj=x=>[x[0],-x[1],x[2],-x[3]], scale=(x,k)=>x.map(v=>v*BigInt(k));
function mul(x,y){let r=z();for(let a=0;a<4;a++)for(let b=0;b<4;b++)r[a^b]+=x[a]*y[b]*((a&1)&&(b&1)?-1n:1n)*((a&2)&&(b&2)?3n:1n);return r}
const eq=(x,y)=>x.every((v,i)=>v===y[i]),norm=x=>mul(x,conj(x)),corr=(x,y)=>x.reduce((s,v,i)=>add(s,mul(v,conj(y[(i+1)%3]))),z());
let pairPanels=0,factorPanels=0,rankPanels=0,swapPanels=0;
for(let p=-4;p<=4;p++)for(let q=-4;q<=4;q++)for(let r=-4;r<=4;r++)for(let s=-4;s<=4;s++){
 let u=z(1+4*p*r,2*(p-r)),v=z(1+4*q*s,2*(s-q)),w=z(1+4*q*r,2*(r-q)),b=z(1+4*p*s,2*(p-s)); // times4
 for(let e of [-1,1]){
  let o=z(-1,0,0,e),oB=conj(o); // times2
  let U1=add(add(scale(v,2),scale(oB,4)),mul(o,conj(u))),V1=add(add(mul(o,u),scale(oB,4)),scale(conj(v),2));
  let U2=add(add(mul(oB,w),scale(o,4)),scale(conj(b),2)),V2=add(add(scale(b,2),scale(o,4)),mul(oB,conj(w)));
  let im1=mul(sub(u,z(4)),sub(v,z(4)))[1],im2=mul(sub(b,z(4)),sub(w,z(4)))[1];
  ck(eq(sub(norm(U1),norm(V1)),z(0,0,8n*BigInt(e)*im1,0)),"modulus1");
  ck(eq(sub(norm(U2),norm(V2)),z(0,0,8n*BigInt(e)*im2,0)),"modulus2");
  pairPanels++;
 }
 // Twice imaginary products times16 from scaled factors; direct expansion.
 let lhs1=mul(sub(u,z(4)),sub(v,z(4)))[1],lhs2=mul(sub(b,z(4)),sub(w,z(4)))[1];
 ck(lhs1===2n*BigInt((p-q)*(4*r*s-3)+(s-r)*(4*p*q-3)),"linear factor1");
 ck(lhs2===2n*BigInt((p-q)*(4*r*s-3)+(r-s)*(4*p*q-3)),"linear factor2");
 ck(mul(sub(u,z(4)),conj(sub(b,z(4))))[1]===2n*BigInt((s-r)*(4*p*p-3)),"collinearity residual");
 factorPanels++;
}
// Rational helpers; test exact rank-one consistency and tangent identity.
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b===0n)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
const qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qn=a=>[-a[0],a[1]],qs=(a,b)=>qa(a,qn(b)),qd=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),qe=(a,b)=>a[0]===b[0]&&a[1]===b[1],sq=a=>qm(a,a),pos=a=>a[0]>0n;
const half=Q(1,2),threehalf=Q(3,2),h=Q(3,4),one=Q(1),two=Q(2);
for(let S0=-8;S0<=8;S0++)if(S0!==0)for(let u0=-16;u0<=16;u0++)if(u0!==0)for(let v0=-16;v0<=16;v0++)if(v0!==0){
 let S=Q(S0,2),u=Q(u0,4),v=Q(v0,4),p=qm(qa(S,u),half),q=qm(qs(S,u),half),r=qm(qa(S,v),half),s=qm(qs(S,v),half);
 let aa=qd(qs(h,sq(q)),qs(sq(p),sq(q))),bb=qs(one,aa),cc=qd(qs(h,sq(s)),qs(sq(r),sq(s))),dd=qs(one,cc);
 if(![aa,bb,cc,dd].every(pos))continue;
 let K0=qa(Q(3),sq(S)),R1=qm(qa(K0,qm(u,v)),half),R2=qm(qs(K0,qm(u,v)),half);
 let K1=qa(qm(qm(aa,cc),qa(threehalf,qm(two,qm(p,r)))),qm(qm(bb,dd),qa(threehalf,qm(two,qm(q,s)))));
 let K2=qa(qm(qm(aa,dd),qa(threehalf,qm(two,qm(p,s)))),qm(qm(bb,cc),qa(threehalf,qm(two,qm(q,r)))));
 let E=qa(qm(K1,R2),qm(K2,R1));
 ck(qe(E,qm(h,qs(qm(two,K0),qa(sq(u),sq(v))))),"consistency");
 if(E[0]===0n)ck(qe(sq(qa(K1,K2)),qm(Q(4),qm(qm(qm(aa,bb),qm(cc,dd)),sq(qm(u,v))))),"tangent");
 rankPanels++;
}
// Nonvacuous rank-one tangent example scaled by 4: a=(-1+3i,2,2), b=(-sqrt3-i sqrt3,2sqrt3,2sqrt3).
let a=[z(-1,3),z(2),z(2)],b=[z(0,0,-1,-1),z(0,0,2),z(0,0,2)],c=a,d=b;
for(let i=0;i<3;i++)ck(eq(add(norm(a[i]),norm(b[i])),z(16)),"literal unit");
for(let w0 of [a,b,c,d])ck(eq(corr(w0,w0),z()),"incident flat");
let F=a.map((x,i)=>mul(conj(x),c[i])),G=b.map((x,i)=>mul(x,conj(d[i]))),H=a.map((x,i)=>mul(conj(x),d[i])),K=b.map((x,i)=>neg(mul(x,conj(c[i]))));
let V1=F.map((x,i)=>sub(x,G[i])),V2=H.map((x,i)=>sub(x,K[i]));ck(eq(corr(V1,V1),z())&&eq(corr(V2,V2),z()),"tangent actual relative flat");
for(let i=0;i<3;i++)for(let j=0;j<3;j++){ck(((3-i)%3*j)%3===((3-j)%3*i)%3,"Fourier swap");swapPanels++}
console.log(JSON.stringify({pairPanels,factorPanels,rankPanels,swapPanels,tangentActual:true}));
