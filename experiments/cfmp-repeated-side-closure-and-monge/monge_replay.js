// Exact rational controls for the analytic derivative identity; not a numerical approximation to arcosh.
const Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);let g=(a,b)=>b?g(b,a%b):a<0n?-a:a,k=g(n,d);return [n/k,d/k]},add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),eq=(a,b)=>a[0]*b[1]===a[1]*b[0],gt=(a,b)=>a[0]*b[1]>a[1]*b[0],u=Q(1),z=Q(0),ok=x=>{if(!x)throw Error("assert")};
function hyp(t){return [div(add(u,sq(t)),sub(u,sq(t))),div(mul(Q(2),t),sub(u,sq(t)))]}
let count=0,diagonal=0;
for(let i=1;i<12;i++)for(let j=1;j<12;j++)for(let h=2;h<15;h++){let o=Q(h,1),[x,y]=hyp(Q(i,13)),[p,q]=hyp(Q(j,13));ok(eq(sub(sq(x),sq(y)),u)&&eq(sub(sq(p),sq(q)),u));
let K=add(mul(x,p),mul(o,mul(y,q))),Kq=add(mul(y,p),mul(o,mul(x,q))),Kp=add(mul(x,q),mul(o,mul(y,p))),Kqp=add(mul(y,q),mul(o,mul(x,p)));
ok(eq(sub(mul(K,Kqp),mul(Kq,Kp)),o));let num=sub(mul(Kqp,sub(sq(K),u)),mul(K,mul(Kq,Kp))),expected=mul(sub(sq(o),u),mul(y,q));ok(eq(num,expected)&&gt(expected,z));count++;
let A=div(sub(o,u),Q(2)),L=mul(add(sq(x),mul(A,sq(y))),add(sq(p),mul(A,sq(q)))),R=sq(add(mul(x,p),mul(A,mul(y,q))));
ok(eq(sub(L,R),mul(A,sq(sub(mul(x,q),mul(p,y)))))&&(i===j?eq(L,R):gt(L,R)));diagonal++}
console.log("PASS",count,"exact mixed derivative panels,",diagonal,"strict diagonal Cauchy controls");
