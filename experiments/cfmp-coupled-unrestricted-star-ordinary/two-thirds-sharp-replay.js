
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

const P=sub(mul(U,add(Aa,Ab,Ac)),mul(Aa,Ab,Ac)),Dprod=mul(add(sq(Aa),U),add(sq(Ab),U),add(sq(Ac),U)),T=sub(mul(c(4),sq(P)),Dprod);
function shift(P,k){let out=new Map;for(let [e,a] of P){let [j,p,q,z]=e.split(",").map(Number);let K=BigInt(k),comb=1n;for(let i=0;i<=j;i++){let E=[i,p,q,z].join(","),A=a*comb*K**BigInt(j-i);out.set(E,(out.get(E)||0n)+A);comb=comb*BigInt(j-i)/BigInt(i+1);}}return new Map([...out].filter(([k,v])=>v!==0n))}

const V=sub(add(mul(Aa,Ab),mul(Ab,Ac),mul(Ac,Aa)),U);

function shRat(P,a,b){let out=new Map,deg=Math.max(...[...P.keys()].map(k=>+k.split(",")[0]));for(let[e,k]of P){let E=e.split(",").map(Number),j=E[0],comb=1n;for(let i=0;i<=j;i++){E[0]=i;let n=E.join(","),v=k*comb*BigInt(a)**BigInt(j-i)*BigInt(b)**BigInt(deg-j);out.set(n,(out.get(n)||0n)+v);comb=comb*BigInt(j-i)/BigInt(i+1)}}return new Map([...out].filter(([k,v])=>v!==0n))}

const Z=sub(T,mul(sq(mul(X,K,Y)),V)),R=shRat(Z,17,10),bad=[...R].filter(([k,v])=>v<0n);
ok(R.size===333&&bad.length===2&&bad.every(([k,v])=>["0,0,6,0","0,1,5,0"].includes(k)),"333 coefficient certificate");
const F=add(mul(c(24),sq(sq(x))),mul(c(-28),cub(x)),mul(c(-50),sq(x)),mul(c(27),x),c(33));
const extract=(p,q,z)=>new Map([...Z].filter(([k,v])=>{let E=k.split(",").map(Number);return E[1]===p&&E[2]===q&&E[3]===z}).map(([k,v])=>[k.split(",")[0]+",0,0,0",v]));
ok(sub(extract(0,6,0),mul(c(2),F)).size===0&&sub(extract(1,5,0),mul(c(6),F)).size===0,"quartic exact");
ok(R.get("0,0,0,6")===57820780800n,"strict witness coefficient");
const evalF=(a,b)=>24n*a**4n-28n*a**3n*b-50n*a*a*b*b+27n*a*b**3n+33n*b**4n;
ok(evalF(17n,10n)<0n&&evalF(173n,100n)>0n&&173n*173n<3n*100n*100n,"root < sqrt3");
ok(69n*32n<9n*269n&&5n*64n>17n*17n,"guard five angle");
console.log(JSON.stringify({coefficients:R.size,exceptional:bad.map(([k,v])=>[k,v.toString()]),strictCoefficient:R.get("0,0,0,6").toString(),F17:evalF(17n,10n).toString(),F173:evalF(173n,100n).toString()}));
