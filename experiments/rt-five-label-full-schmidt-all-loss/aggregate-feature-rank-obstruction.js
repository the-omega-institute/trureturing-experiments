const F=(a,b=1)=>[BigInt(a),BigInt(b)],mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),div=(x,y)=>[x[0]*y[1],x[1]*y[0]],eq=(x,y)=>x[0]*y[1]===y[0]*x[1],lt=(x,y)=>x[0]*y[1]<y[0]*x[1],sum=x=>x.reduce(add,F(0));let n=0;const ck=b=>{if(!b)throw Error("bad "+n);n++};
for(let a=1;a<=20;a++)for(let b=1;b<=15;b++)for(let c=1;c<=8;c++){
 const A=F(a,100),B=F(b,100),X=F(c,20),Y=div(neg(X),add(F(1),mul(X,sub(A,B)))); // X+Y=(B-A)XY
 ck(eq(add(X,Y),mul(sub(B,A),mul(X,Y))));
 const f=u=>mul(add(F(1),mul(u,X)),add(F(1),mul(u,Y))),P=add(F(1),mul(mul(A,B),mul(X,Y)));
 ck(eq(f(A),P));ck(eq(f(neg(B)),P));
 const t=F(4,5),delta=sub(F(1),t);ck(lt(mul(A,B),delta));ck(lt(neg(mul(X,Y)),t));ck(lt(t,P));
 // Equal weighted means when all h on opposite ordered groups coincide; strict separation gives strict means.
 const H=[F(a+b),F(a+b+1)],L=[F(a),F(a+1)],m=v=>div(sum(v),F(2));if(b>1)ck(lt(m(L),m(H)));
}
console.log("PASS",n);
