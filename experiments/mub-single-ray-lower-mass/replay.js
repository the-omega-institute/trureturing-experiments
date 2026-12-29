// Exact arithmetic replay for the quantitative single-ray lower mass theorem.
"use strict";
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const lt=(a,b)=>a[0]*b[1]<b[0]*a[1],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],le=(a,b)=>!lt(b,a);
const abs=a=>Q(a[0]<0n?-a[0]:a[0],a[1]);
const sq=a=>mul(a,a),cube=a=>mul(sq(a),a),zero=Q(0),one=Q(1);
let checks=0;const ck=(h,l)=>{if(!h)throw Error(l);checks++};
const t=Q(1,100),e=div(sq(t),Q(3)),ell=div(sq(sq(t)),Q(648));
ck(eq(ell,Q(1,64800000000)),"lower mass threshold");
ck(eq(mul(Q(72),ell),sq(e)),"external axis error square");
ck(lt(sq(Q(19,20)),Q(15,16)),"line projection denominator");
ck(lt(Q(40,39),sq(Q(51,50)))&&le(Q(51,50),Q(21,20)),"line distance factors");
ck(lt(Q(1,10),Q(1,9)),"n,m Gram inverse lower");
ck(eq(add(mul(Q(21,20),t),sq(t)),mul(Q(53,50),t)),"n2 distance");
ck(lt(mul(Q(4,3),add(sq(sq(t)),sq(mul(Q(53,50),t)))),sq(mul(Q(5,4),t))),"m3 projection");
ck(eq(mul(Q(21,20),Q(5,4)),Q(21,16)),"m3 distance");
ck(eq(add(e,sq(t)),div(t,Q(75))),"n0 dot n");
ck(le(add(e,mul(Q(21,16),t)),mul(Q(4,3),t)),"n0 dot m");
ck(lt(mul(Q(3,2),add(sq(div(t,Q(75))),sq(mul(Q(4,3),t)))),sq(mul(Q(5,3),t))),"n0 horizontal projection");
ck(eq(mul(Q(21,20),Q(5,3)),Q(7,4)),"n0 vertical line distance");
ck(le(add(e,mul(Q(7,4),t)),mul(Q(9,5),t)),"other-axis b bound");
ck(eq(add(mul(Q(21,20),mul(Q(9,5),t)),sq(t)),mul(Q(19,10),t)),"all n distance");
ck(lt(mul(Q(8,3),sq(mul(Q(19,10),t))),sq(mul(Q(25,8),t))),"all m projection");
ck(lt(mul(Q(21,20),Q(25,8)),Q(33,10)),"all m distance");
ck(lt(mul(Q(25,8),t),Q(1,4)),"projection factors applicable");
ck(lt(div(mul(Q(33,10),t),Q(2)),Q(1,4)),"quaternion phase factor applicable");
ck(lt(sq(mul(mul(Q(2),Q(51,100)),Q(33,10))),Q(12)),"plus overlap error factor less than two");
ck(eq(mul(Q(2),t),Q(1,50)),"plus overlap tolerance");
ck(lt(Q(1,60),sq(Q(13,100)))&&lt(sq(Q(1,4)),Q(1,15)),"exact target imaginary/J coordinates");
ck(eq(sub(Q(1,2),Q(1,50)),Q(12,25))&&eq(add(Q(13,100),Q(1,50)),Q(3,20)),"plus scalar bounds");
ck(eq(sub(Q(1,4),Q(1,50)),Q(23,100)),"plus J bound");
ck(lt(sub(Q(2,3),sq(Q(12,25))),Q(4,9)),"minus scalar mass cap");
ck(eq(mul(div(Q(3,20),Q(12,25)),Q(2,3)),Q(5,24)),"minus real cap");
ck(lt(div(Q(1,50),Q(23,100)),Q(1,10)),"minus J cap");
const R=add(add(cube(Q(5,24)),mul(Q(3),Q(5,24))),Q(3,10));ck(lt(R,one),"scalar holonomy cap");
const dot=(a,b)=>a.map((x,i)=>mul(x,b[i])).reduce(add,zero);
const cross=(a,b)=>[sub(mul(a[1],b[2]),mul(a[2],b[1])),sub(mul(a[2],b[0]),mul(a[0],b[2])),sub(mul(a[0],b[1]),mul(a[1],b[0]))];
function qmul(a,b){const v=a.slice(1),w=b.slice(1),c=cross(v,w);
 return [sub(mul(a[0],b[0]),dot(v,w)),...v.map((x,i)=>add(add(mul(a[0],w[i]),mul(b[0],x)),c[i]))]}
function formula(a,b,c){const v=a.slice(1),w=b.slice(1),z=c.slice(1);return sub(sub(sub(sub(mul(mul(a[0],b[0]),c[0]),mul(a[0],dot(w,z))),mul(b[0],dot(v,z))),mul(c[0],dot(v,w))),dot(cross(v,w),z))}
function unit(x,y,z){let S=add(add(sq(x),sq(y)),sq(z)),d=add(one,S);return [div(sub(one,S),d),div(mul(Q(2),x),d),div(mul(Q(2),y),d),div(mul(Q(2),z),d)]}
const Us=[];
for(let a=-8;a<=8;a++)for(let b=-1;b<=1;b++)for(let c=-8;c<=8;c++){
 const u=unit(Q(a,8),Q(b,20),Q(c,8));ck(eq(dot(u,u),one),"literal rational unit");
 if(le(abs(u[0]),Q(5,24))&&le(abs(u[2]),Q(1,10)))Us.push(u)
}
let products=0;
for(let i=0;i<Us.length;i++)for(let j=0;j<Us.length;j++){
 const a=Us[i],b=Us[j],c=Us[(37*i+23*j)%Us.length],p=qmul(qmul(a,b),c)[0];
 ck(eq(p,formula(a,b,c)),"literal quaternion cyclic scalar identity");
 ck(le(abs(p),R),"uniform sign-free scalar bound");products++;
}
console.log(JSON.stringify({checks,unitPanels:Us.length,products,lower:"1/64800000000",scalarCap:R.map(String)}));
