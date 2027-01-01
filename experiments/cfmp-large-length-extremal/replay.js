const g=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const Q=(n,d=1n)=>{let z=g(n,d);if(d<0n)z=-z;return [n/z,d/z]};
const A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),S=(a,b)=>Q(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),I=a=>Q(a[1],a[0]),D=(a,b)=>M(a,I(b)),N=a=>Q(-a[0],a[1]),E=(a,b)=>a[0]*b[1]===b[0]*a[1],P=a=>a[0]>0n,sq=a=>M(a,a),one=Q(1n),zero=Q(0n),two=Q(2n),three=Q(3n);
function raw(r,a,b,o,c,d){
 let n=S(A(A(M(a,b),M(c,d)),A(M(r,M(a,c)),M(r,M(b,d)))),M(S(sq(r),one),o));
 let d1=S(A(A(sq(r),sq(a)),A(sq(d),M(two,M(r,M(a,d))))),one);
 let d2=S(A(A(sq(r),sq(b)),A(sq(c),M(two,M(r,M(b,c))))),one);
 return {n,d1,d2,cos2:D(sq(n),M(d1,d2))}
}
let grid=0,deriv=0;
for(let i=5n;i<=40n;i++)for(let j=5n;j<=80n;j++){
 let t=Q(i,4n),u=Q(j,4n),t2=sq(t),a=S(A(u,M(two,t2)),one),b=S(M(two,u),one);
 let ca=D(A(u,t2),a),cb2=D(M(t2,A(u,one)),M(a,b));
 let r1=raw(t,t,t,u,u,u),r2=raw(u,t,u,t,u,t);
 if(!E(r1.cos2,sq(ca))||!E(r2.cos2,cb2)||!P(r1.n)||!P(r2.n)||!P(S(one,r1.cos2))||!P(S(one,r2.cos2)))throw Error("raw");
 grid++;
 let cap=D(S(t2,one),sq(a));
 let fp=M(cb2,S(I(A(u,one)),A(I(a),D(two,b))));
 let ratioSq=D(M(M(Q(4n),sq(cap)),M(cb2,S(one,cb2))),M(S(one,sq(ca)),sq(fp)));
 let expected=M(M(Q(4n),D(S(t2,one),t2)),M(D(S(u,one),A(u,one)),sq(D(M(b,A(u,one)),A(M(b,A(u,one)),M(three,a))))));
 if(!E(ratioSq,expected))throw Error("deriv");deriv++
}
const F=(a,b=zero)=>[a,b],FA=(a,b)=>F(A(a[0],b[0]),A(a[1],b[1])),FM=(a,b)=>F(A(M(a[0],b[0]),M(two,M(a[1],b[1]))),A(M(a[0],b[1]),M(a[1],b[0]))),FN=a=>F(N(a[0]),N(a[1])),FE=(a,b)=>E(a[0],b[0])&&E(a[1],b[1]);
function det(m){if(m.length===0)return F(one);let out=F(zero);for(let j=0;j<m.length;j++){let term=FM(m[0][j],det(m.slice(1).map(r=>r.filter((_,i)=>i!==j))));out=FA(out,j%2?FN(term):term)}return out}
let G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?F(one):i===0||j===0?F(zero,Q(-1n,4n)):F(Q(-3n,4n))));
function cof(i,j){let a=det(G.filter((_,k)=>k!==i).map(r=>r.filter((_,k)=>k!==j)));return (i+j)%2?FN(a):a;}
if(!FE(det(G),F(Q(-343n,128n)))||!FE(cof(0,0),F(Q(-49n,32n))))throw Error("cof");
for(let j=1;j<4;j++){
 if(!FE(cof(0,j),F(zero,Q(49n,64n)))||!FE(cof(j,j),F(zero)))throw Error("cof star");
 for(let k=1;k<4;k++)if(j!==k&&!FE(cof(j,k),F(Q(49n,32n))))throw Error("cof tri")
}
let cbPrime=Q(5n,32n),caPrime=Q(1n,8n);
if(!E(D(sq(caPrime),Q(7n,16n)),Q(1n,28n))||!E(D(sq(cbPrime),M(Q(4n),M(Q(1n,8n),Q(7n,8n)))),Q(25n,448n)))throw Error("angle deriv square");
let slackTimesSqrt7=A(Q(1n,2n),Q(5n,4n));
if(!E(slackTimesSqrt7,Q(7n,4n)))throw Error("slack");
let ratioCoefficient=M(Q(-2n),A(A(Q(1n,2n),Q(1n,2n)),Q(3n,2n)));
if(!E(ratioCoefficient,Q(-5n)))throw Error("ratio coefficient");
let lambdaCheck=0;
for(let i=51n;i<100n;i++){
 let c=Q(i,100n),lhs=D(S(A(M(two,sq(c)),c),one),M(two,S(one,sq(c)))),rhs=D(S(M(two,c),one),M(two,S(one,c)));
 if(!E(lhs,rhs))throw Error("lambda");lambdaCheck++
}
console.log({grid,deriv,cofactors:"pass",slack:"sqrt7/4",ratioCoeff:"-5",lambdaCheck,exact:"pass"});
