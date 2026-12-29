const ok=x=>{if(!x)throw Error("assert")};function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;const z=g(n,d);return[n/z,d/z]}
const plus=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],le=(a,b)=>!lt(b,a),eq=(a,b)=>le(a,b)&&le(b,a),sq=a=>mul(a,a);
const one=Q(1),two=Q(2),cap=a=>div(one,plus(two,mul(Q(13),plus(one,div(one,a)))));
let constants=0;for(const a of [Q(15,14),Q(101,100),Q(1003,1000),Q(57,56)]){ok(lt(cap(a),Q(1,27)));constants++}
const controls=[
[Q(1,2025),Q(1,2001)],[Q(29,420),Q(7,100)],[plus(Q(15,14),Q(49,10000)),Q(27,25)],[Q(1,27),Q(10,243)],[Q(1,27),div(Q(2,45),plus(one,Q(1,225)))],
[Q(1,841),Q(3,2006)],[Q(1,1024),Q(1,1002)],[Q(1,27),Q(2,33)],
[Q(1,529),Q(1,500)],[Q(101,401),sq(Q(51,100))],[Q(1,27),div(mul(Q(1,23),Q(199,100)),mul(two,plus(Q(102,100),Q(1,10))))],
[Q(7,27),sq(Q(51,100))],[Q(1,20),sq(Q(9,40))],[Q(1,15),div(mul(Q(1,10),Q(39,20)),mul(two,plus(Q(102,100),Q(9,40))))],
[sq(Q(2,9)),Q(1,20)],[Q(1,15),Q(7,80)],[Q(1,15),Q(1,10)],[Q(1,15),Q(1,12)]];
for(const [a,b]of controls){ok(lt(a,b));constants++}
let panels=0,eligible=0,rejected=0,curve=0;
for(let i=1003;i<=20000;i++){
 const a=Q(i,1000),ac=cap(a),Z2=div(mul(a,sub(a,one)),plus(a,Q(3)));
 ok(eq(sub(mul(Q(4),Z2),sq(sub(a,one))),div(mul(mul(sub(a,one),sub(Q(3),a)),plus(a,one)),plus(a,Q(3)))));curve++;
 for(const D of [div(one,a),one,a])for(const H2 of [div(sub(a,one),two),div(sub(a,one),plus(a,Q(3)))]){
  const h2=mul(D,H2),den=plus(D,h2),bound=plus(sub(one,D),mul(ac,den)),lower=sub(one,D);panels++;
  const goodFloor=le(h2,one), positive=lt(lower,Q(0))||lt(sq(lower),mul(Q(4),h2)),goodCap=le(Q(0),bound)&&le(mul(Q(4),h2),sq(bound));
  if(goodFloor&&positive&&goodCap){eligible++;ok(eq(D,div(one,a))&&eq(H2,div(sub(a,one),plus(a,Q(3))))&&lt(Q(5,2),a)&&lt(a,Q(3)));}else rejected++;
 }
}
console.log({constants,panels,eligible,rejected,curve})
let appendix=0;for(let i=2501;i<3000;i++){const a=Q(i,1000),H2=div(sub(a,one),plus(a,Q(3))),Z2=mul(a,H2);ok(lt(sub(mul(two,H2),a),Q(-1)));ok(lt(Z2,one));ok(lt(div(Z2,sq(a)),sq(div(one,a))));appendix+=3;}console.log({appendix});
