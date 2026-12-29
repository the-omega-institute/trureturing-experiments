const ok=x=>{if(!x)throw Error("assert")};function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;const z=g(n,d);return[n/z,d/z]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],le=(a,b)=>!lt(b,a),sq=a=>mul(a,a),abs=a=>a[0]<0n?neg(a):a;
const z=Q(0),u=Q(1),two=Q(2),three=Q(3);let constants=0,high=0,lowRejected=0,unit=0,unitAllowed=0,monotone=0,pairOrientation=0;
for(const [a,b] of [
[Q(11,217),Q(7,120)],[Q(81,100),Q(77,92)],[Q(16,9),Q(44,23)],[Q(7,5),add(u,mul(Q(11,4),Q(401,450)))],
[add(Q(4,11),Q(7,15)),mul(Q(14,15),Q(401,450))],
[Q(4,11),sq(sub(mul(three,Q(7,30)),mul(Q(4),mul(sq(Q(7,30)),Q(7,30)))))],
[u,add(mul(Q(9,10),Q(199,200)),mul(Q(4,3),sub(Q(1,10),Q(1,6000))))],
[add(Q(201,200),div(sq(Q(201,400)),Q(14))),Q(199,100)],
[Q(9,5),sub(Q(198,100),Q(2,15))],[add(add(Q(1,15),Q(1,200)),Q(1,2000)),Q(9,100)],[mul(Q(3),Q(1,400)),u]
]){ok(lt(a,b));constants++}
function circle(t){return [div(sub(u,sq(t)),add(u,sq(t))),div(mul(two,t),add(u,sq(t)))]}
for(let j=133;j<=141;j++){const h=Q(j,100),a=add(u,sq(h));if(!lt(Q(11,4),a)||!lt(a,three))continue;
const Z2=div(mul(a,sub(a,u)),add(a,three));
for(let n=-500;n<=500;n++){
const [c,s]=circle(Q(n,100));const x=sub(neg(c),mul(h,s)),y=sub(mul(h,c),s);
if(le(abs(x),u)){high++;const Hdot=add(neg(x),mul(h,y));const Klinear=add(x,div(mul(two,y),h));
if(lt(y,z)&&le(Q(-1),Hdot)){ok(lt(Klinear,z)&&lt(u,mul(Z2,sq(Klinear))));lowRejected++}}
const [vx,vy]=circle(Q(n,500));if(!lt(vx,z)){unit++;const Hd=add(neg(vx),mul(h,vy)),Kd=add(vx,div(mul(two,vy),h));
if(le(abs(Hd),u)&&le(mul(Z2,sq(Kd)),u)){ok(le(z,vy)&&lt(vy,Q(1,10)));unitAllowed++}}
}
}
for(let k=-20;k<=20;k++)for(let l=21;l<=25;l++)for(let i=0;i<20;i++){
const A=circle(Q(i,400)),B=circle(Q(i+1,400)),dot=(P,N)=>add(mul(P[0],N[0]),mul(P[1],N[1]));
ok(lt(dot(A,[Q(k),Q(l)]),dot(B,[Q(k),Q(l)])));ok(lt(dot(B,[Q(k),Q(-l)]),dot(A,[Q(k),Q(-l)])));monotone+=2;
}
for(let i=-20;i<=20;i++)for(let j=i+1;j<=20;j++)for(let k=0;k<10;k++){
const P=circle(Q(i,20)),R=circle(Q(j,20)),M=circle(Q(k,200)); // ordered upper band after quarter-turn
const p=[neg(P[1]),P[0]],r=[neg(R[1]),R[0]];if(!lt(z,p[1])||!lt(z,r[1]))continue;
const dp=add(mul(p[0],M[0]),mul(p[1],M[1])),dr=add(mul(r[0],M[0]),mul(r[1],M[1]));
if(lt(z,dp)&&lt(dr,z)){ok(true);pairOrientation++;}
ok(!(lt(dp,z)&&lt(z,dr)));
}
console.log({constants,high,lowRejected,unit,unitAllowed,monotone,pairOrientation})
