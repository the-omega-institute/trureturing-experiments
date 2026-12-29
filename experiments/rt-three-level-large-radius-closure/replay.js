const ok=x=>{if(!x)throw Error("assert")};function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;const z=g(n,d);return[n/z,d/z]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],le=(a,b)=>!lt(b,a),sq=a=>mul(a,a),abs=a=>a[0]<0n?neg(a):a,eq=(a,b)=>le(a,b)&&le(b,a);
const z=Q(0),u=Q(1),two=Q(2),three=Q(3),dot=(P,R)=>add(mul(P[0],R[0]),mul(P[1],R[1])),det=(P,R)=>sub(mul(P[0],R[1]),mul(P[1],R[0])),scale=(a,P)=>P.map(x=>mul(a,x)),sum=(P,R)=>P.map((x,i)=>add(x,R[i]));
let constants=0,grid=0,both=0,edgeGap=0,arc=0,monotone=0,quadratic=0;
for(const [a,b] of [[Q(4,11),sq(Q(50,81))],[Q(4,3),Q(7,5)],[Q(7,15),Q(401,450)],[add(Q(4,11),Q(7,15)),mul(Q(14,15),Q(401,450))],[Q(9,5),Q(48,25)],
[sub(two,mul(Q(48,25),Q(2,9))),Q(8,5)],[add(Q(8,5),Q(16,350)),Q(48,25)],[Q(20,15),Q(28,15)],[Q(8,5),sub(Q(194,100),Q(3,10))],[Q(1,8),Q(3,11)],
[Q(16,275),Q(1,16)],[Q(1,4),Q(7,11)],[Q(4,3),Q(2)],[Q(13,15),Q(6,5)],[Q(1,3),Q(2,5)],[Q(4,3),Q(8,5)]]){ok(lt(a,b));constants++}
ok(eq(add(add(Q(1,15),Q(2,25)),Q(20,375)),Q(1,5)));constants++;
function circle(t){return [div(sub(u,sq(t)),add(u,sq(t))),div(mul(two,t),add(u,sq(t)))]}
for(let j=134;j<=300;j+=2){let h=Q(j,100),a=add(u,sq(h));if(lt(a,Q(11,4)))continue;let U=[],D=[];
for(let k=-20;k<=20;k++){const [c,s]=circle(Q(k,100)),P=[sub(c,mul(h,s)),add(s,mul(h,c))];if(le(abs(P[0]),u)&&lt(z,P[1])){U.push(P);D.push([P[0],neg(P[1])])}}
for(const P of U)for(const R of D){grid++;if(le(Q(-1),dot(P,R))){both++;ok(le(Q(3,4),mul(P[0],R[0])));ok(le(Q(3,4),abs(P[0]))&&le(Q(3,4),abs(R[0])));ok(le(a,three))}}
for(const P of U)for(const R of U){if(le(Q(3,4),abs(P[0]))&&le(Q(3,4),abs(R[0]))&&lt(z,mul(P[0],R[0]))&&le(a,three)){const ds=dot(sum(P,scale(Q(-1),R)),sum(P,scale(Q(-1),R)));ok(lt(div(ds,mul(Q(4),a)),sq(Q(7,30))));edgeGap++}}
for(let i=-30;i<30;i++){const A=circle(Q(i,100)),B=circle(Q(i+1,100));
for(const P of U){if(lt(z,det(A,P))&&lt(z,det(B,P))&&le(abs(dot(A,P)),u)&&le(abs(dot(B,P)),u)){ok(lt(dot(A,P),dot(B,P)));arc++;
for(const R of U){if(lt(z,det(A,R))&&lt(z,det(B,R))&&le(abs(dot(A,R)),u)&&le(abs(dot(B,R)),u)){const N=sum(scale(Q(-3,2),P),scale(div(Q(-1),a),R));ok(lt(dot(B,N),dot(A,N)));monotone++}}}}
}
}
for(let p=1;p<=20;p++)for(let k=0;k<=15;k++)for(let h=1;h<=50;h+=7){const D=Q(p),s2=Q(k,375),delta=Q(1,15+h),t=sub(u,delta),rhs=add(neg(delta),mul(sub(mul(delta,D),mul(two,t)),s2));ok(lt(rhs,z));ok(lt(abs(rhs),Q(1,5)));quadratic++}
console.log({constants,grid,both,edgeGap,arc,monotone,quadratic})
