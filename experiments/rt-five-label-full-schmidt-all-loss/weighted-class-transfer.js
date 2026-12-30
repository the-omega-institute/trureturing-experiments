let n=0;const ck=b=>{if(!b)throw Error("bad "+n);n++},F=(a,b=1)=>[BigInt(a),BigInt(b)],mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],div=(x,y)=>[x[0]*y[1],x[1]*y[0]],eq=(x,y)=>x[0]*y[1]===y[0]*x[1],lt=(x,y)=>x[0]*y[1]<y[0]*x[1],sum=x=>x.reduce(add,F(0));
for(let a=1;a<=20;a++)for(let b=1;b<=15;b++){
 const A=[F(10+a),F(11+a)],B=[F(3),F(4)],C=[F(1),F(2)],t=F(9,10),ws=[F(a,a+b),F(b,a+b)];
 const mh=xs=>sum(xs.map((q,i)=>mul(q,ws[i]))),mi=xs=>sum(xs.map((q,i)=>mul(div(F(1),q),ws[i]))),gain=(X,Y)=>mul(t,mul(mh(X),mi(Y)));
 let direct=F(0);for(let i=0;i<2;i++)for(let j=0;j<2;j++)direct=add(direct,mul(mul(ws[i],ws[j]),mul(t,div(A[i],B[j]))));
 ck(eq(direct,gain(A,B)));ck(lt(gain(B,C),gain(A,C)));ck(lt(gain(A,B),gain(A,C)));
 // Original ratio telescoping under arbitrary representative prices represented by their positive square roots.
 const P=[F(a+1),F(a+b+1),F(a+b+2),F(a+b+3)],c=[F(11,10),F(1),F(1)];
 const K=c.map((v,i)=>mul(v,div(P[i],P[i+1]))),prod=K.reduce(mul,F(1));ck(eq(prod,mul(c.reduce(mul,F(1)),div(P[0],P[3]))));ck(lt(div(P[0],P[3]),prod));
}
console.log("PASS",n);
