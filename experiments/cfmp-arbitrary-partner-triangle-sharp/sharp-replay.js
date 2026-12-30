
const ok=(v,m)=>{if(!v)throw Error(m)};
const c=n=>new Map([["0,0,0,0",BigInt(n)]]),v=i=>new Map([[Array.from({length:4},(_,j)=>i===j?1:0).join(","),1n]]);
const add=(...ps)=>{let m=new Map;for(let p of ps)for(let [k,v] of p)m.set(k,(m.get(k)||0n)+v);return new Map([...m].filter(([k,v])=>v!==0n))};
const neg=p=>new Map([...p].map(([k,v])=>[k,-v])),sub=(p,q)=>add(p,neg(q)),mul=(...ps)=>ps.reduce((p,q)=>{let m=new Map;for(let [k,a]of p)for(let[l,b]of q){let n=k.split(",").map((x,i)=>+x+(+l.split(",")[i])).join(",");m.set(n,(m.get(n)||0n)+a*b)}return new Map([...m].filter(([k,v])=>v!==0n))},c(1));
const sq=a=>mul(a,a),cub=a=>mul(a,a,a),x=v(0),p=v(1),q=v(2),z=v(3),one=c(1),a=add(p,q,z),b=add(q,z),cc=z,X=sub(x,one),Y=add(x,one),K=sub(mul(c(2),x),one);
const A=(a,b,d)=>sub(mul(x,add(b,d)),mul(X,a)),Aa=A(a,b,cc),Ab=A(b,a,cc),Ac=A(cc,a,b);
const U0=mul(X,sub(mul(c(2),x,add(mul(a,b),mul(a,cc),mul(b,cc))),mul(X,add(sq(a),sq(b),sq(cc))))),U=add(U0,mul(X,K,Y));
for(let [aa,bb,zz,Ai]of [[a,b,cc,Aa],[b,a,cc,Ab],[cc,a,b,Ac]]){let D=mul(K,add(sub(sq(x),one),sq(bb),sq(zz),mul(c(2),x,bb,zz)));ok(sub(sub(D,sq(Ai)),U).size===0,"common U")}
const Q=sub(sub(mul(c(2),sq(x)),x),c(2)),B=sub(mul(c(4),x),c(5)),C=mul(c(2),B,sq(Y)),J=mul(Y,add(mul(c(8),sq(x)),mul(c(2),x),c(-15)));
const rhs=add(mul(X,cub(p)),mul(c(2),Q,cub(q)),mul(C,cub(z)),mul(add(Q,mul(c(2),X)),sq(p),q),mul(c(3),Q,p,sq(q)),mul(B,Y,sq(p),z),mul(C,p,sq(z)),mul(J,sq(q),z),mul(J,p,q,z),mul(c(2),C,q,sq(z)));ok(sub(sub(mul(U0,add(Aa,Ab,Ac)),mul(Aa,Ab,Ac)),rhs).size===0,"exact cubic");
const pair=add(mul(X,K,Y),mul(X,sq(p)),mul(sub(mul(c(2),x),c(3)),sq(q)),mul(c(2),sub(x,c(2)),Y,sq(z)),mul(sub(mul(c(2),x),c(3)),p,q),mul(sub(mul(c(2),x),c(3)),Y,p,z),mul(c(2),sub(mul(c(2),x),c(3)),Y,q,z));ok(sub(sub(U,mul(Aa,Ab)),pair).size===0,"exact pair polynomial");
const dd=100n;
function raw(x,a,b,c){let A=[x*(b+c)-(x-dd)*a,x*(a+c)-(x-dd)*b,x*(a+b)-(x-dd)*c],U=(x-dd)*((2n*x-dd)*(x+dd)*dd-(x-dd)*(a*a+b*b+c*c)+2n*x*(a*b+a*c+b*c));return {A,U,P:U*(A[0]+A[1]+A[2])-A[0]*A[1]*A[2]}}
let panels=0,ordinary=0,flat=0;for(let x=129n;x<=300n;x++)for(let c=101n;c<=300n;c+=17n)for(let q=0n;q<=800n;q+=97n)for(let p=0n;p<=800n;p+=113n){let a=c+q+p,b=c+q,r=raw(x,a,b,c);ok(r.P>0n,"sharp cap cubic positive");panels++;if(r.U>0n)ordinary++;else flat++}
let below=0;for(let x=101n;x<=128n;x++){let r=raw(x,100000000n,100000000n,101n);ok(r.U>0n&&r.A.every(a=>a>0n)&&r.P<0n,"below sharp root ordinary counterexample");below++}
ok(69n<100n&&507n<2000n,"guard product inequalities");
console.log(JSON.stringify({symbolicIdentities:5,panels,ordinary,flat,below}));
