const ok=x=>{if(!x)throw Error("assert")};function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;const z=g(n,d);return[n/z,d/z]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],le=(a,b)=>!lt(b,a),sq=a=>mul(a,a),eq=(a,b)=>le(a,b)&&le(b,a);const zero=Q(0),one=Q(1),two=Q(2),four=Q(4);let identities=0,sign=0,outer=0,cyclic=0;
for(let i=1003;i<=2334;i+=7)for(let j=30;j<=100;j++){const a=Q(i,1000),z=Q(j,100),p2=div(mul(a,add(one,z)),two),u2=div(mul(a,sub(one,z)),two),x2=div(sq(sub(mul(a,z),one)),mul(four,p2)),L=add(sub(one,div(one,a)),mul(two,x2)),R2=mul(mul(four,u2),sub(div(one,a),x2)),factor=mul(mul(sq(add(a,one)),z),sub(mul(two,a),mul(add(sq(a),one),z))),diff=mul(mul(sq(a),sq(add(one,z))),sub(R2,sq(L)));ok(eq(diff,factor));identities++;
if(le(mul(a,z),one)){ok(lt(zero,diff)&&lt(zero,sub(div(one,a),x2)));sign++}
if(le(Q(1,2),z)||le(a,Q(5,4))){ok(lt(mul(mul(two,a),sub(one,z)),sq(add(one,mul(a,z)))));outer++}
}
for(let a=11;a<60;a++)for(let b=11;b<60;b++)for(let c=11;c<60;c++)for(let d=11;d<60;d++){const e=60-a-b-c-d;if(e<=10)continue;const g=[a,b,c,d,e],twoGap=g.map((x,i)=>x+g[(i+1)%5]);ok(twoGap.every(x=>x<30)&&Math.max(...twoGap)>=24);cyclic++}
ok(lt(sq(Q(11,5)),Q(5)));console.log({identities,sign,outer,cyclic})
