const ok=x=>{if(!x)throw Error("assert")};function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;const z=g(n,d);return[n/z,d/z]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],le=(a,b)=>!lt(b,a),sq=a=>mul(a,a),eq=(a,b)=>le(a,b)&&le(b,a);const one=Q(1),two=Q(2),zero=Q(0),dot=(x,y)=>add(mul(x[0],y[0]),mul(x[1],y[1]));
let products=0,reflected=0,opposite=0,strict=0,radial=0;
for(let i=1003;i<=2334;i+=3){const a=Q(i,1000),ds=[div(one,a),one,a];for(const B of ds)for(const C of ds){if(eq(mul(B,C),one)){ok((eq(B,one)&&eq(C,one))||eq(B,a)||eq(C,a));products++}else{const d=mul(B,C);ok(lt(d,Q(500,501))||lt(Q(501,500),d));products++}}ok(lt(div(one,a),Q(500,501)));radial++}
function circle(t){return [div(sub(one,sq(t)),add(one,sq(t))),div(mul(two,t),add(one,sq(t)))]}
for(let i=1;i<=100;i++){const [v,h]=circle(Q(i,500));const x=neg(h),X=[x,v],Y=[x,neg(v)],Yp=[h,v];
ok(eq(add(one,dot(X,Y)),mul(two,sq(x))));reflected++;ok(eq(sub(one,dot(X,Yp)),mul(two,sq(x))));opposite++;
for(let j=1;j<=10;j++){const t=Q(99-j,100);if(lt(h,Q(1,4))){ok(lt(h,mul(t,v)));strict++;}}
}
ok(lt(Q(7,3),Q(4)));console.log({products,reflected,opposite,strict,radial})
