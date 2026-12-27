// Exact rational verification for asymmetric MUB mean-box extension.
const f=(n,d=1)=>[BigInt(n),BigInt(d)];
const add=([a,b],[c,d])=>[a*d+b*c,b*d],sub=([a,b],[c,d])=>[a*d-b*c,b*d],mul=([a,b],[c,d])=>[a*c,b*d],sq=x=>mul(x,x),lt=([a,b],[c,d])=>a*d<c*b,sum=(...a)=>a.reduce(add,f(0));
let checks=0;const ck=(x,m)=>{if(!x)throw Error(m);checks++};
const C=f(1,19),E=f(81,100),m=f(1,20),n=f(3,5),gu=f(1,37),gv=f(91,200),fu=f(99,100),fv=f(89,100);
ck(lt(mul(sq(m),add(f(1),C)),sq(C)),"C covariance");
ck(lt(mul(sq(n),add(f(1),E)),sq(E)),"E covariance");
for(let [G,cov]of [[gu,C],[gv,E]]){
 const b=sub(f(1),mul(f(2),sq(G)));ck(lt(f(0),b),"positive handed floor");ck(lt(sq(b),sub(f(1),sq(cov))),"minor polarization");
}
ck(lt(sq(fu),sub(f(1),sq(gu))),"major U");
ck(lt(sq(fv),sub(f(1),sq(gv))),"major V");
ck(lt(f(17,5),mul(f(4),sub(mul(fu,fv),mul(gu,gv)))),"same-handed floor");
ck(lt(sq(f(99,100)),sub(f(1),sq(m))),"intercept U");
ck(!lt(sub(f(1),sq(n)),sq(f(4,5)))&&!lt(sq(f(4,5)),sub(f(1),sq(n))),"intercept V equality");
ck(lt(add(mul(m,n),mul(f(10,7),add(mul(sq(m),f(100,199)),mul(sq(n),f(5,9))))),f(8,25)),"M bound");
const H=mul(f(2),sq(add(m,n)));
ck(!lt(H,f(169,200))&&!lt(f(169,200),H),"BD bound");
ck(lt(sq(f(9,4)),sub(f(6),H)),"corner component floor");
ck(lt(add(f(8,25),f(169,930)),f(51,100)),"combined perturbation");
ck(lt(add(f(5,2),f(51,100)),f(17,5)),"same handed small d");
ck(lt(f(4),sub(f(5),f(51,100))),"same handed large d");
ck(lt(add(mul(f(4),add(gu,gv)),f(51,100)),f(49,20)),"opposite hand");
for(let [x,o]of [[m,f(799,2400)],[n,f(41,150)]]){let z=mul(sub(f(2),sq(x)),f(1,6));ck(!lt(z,o)&&!lt(o,z),"offset exact")}
console.log(JSON.stringify({status:"PASS",checks}));