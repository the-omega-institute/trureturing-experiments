let n=0;const ck=b=>{if(!b)throw Error("bad "+n);n++};const F=(a,b=1)=>[BigInt(a),BigInt(b)],mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],div=(x,y)=>[x[0]*y[1],x[1]*y[0]],eq=(x,y)=>x[0]*y[1]===y[0]*x[1],lt=(x,y)=>x[0]*y[1]<y[0]*x[1],add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]];
for(let a=1;a<=20;a++)for(let b=1;b<=15;b++){
 const s=F(a,a+b),P=F(b+a+1,b+a+2);
 ck(lt(mul(s,s),F(1)));ck(!eq(mul(mul(s,s),P),P));ck(lt(P,F(1)));
 const n1=F(a),n2=F(b),k=F(2),pi=F(a+b),gain=F(11,10);
 ck(eq(add(mul(mul(mul(k,n1),pi),gain),mul(mul(mul(k,n2),pi),gain)),mul(mul(mul(k,add(n1,n2)),pi),gain)));
 ck(lt(mul(F(9,10),F(4,5)),mul(F(11,10),F(12,10))));
}
console.log("PASS",n);
