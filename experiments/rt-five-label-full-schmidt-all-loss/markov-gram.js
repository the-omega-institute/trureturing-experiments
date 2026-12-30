const F=(a,b=1)=>[BigInt(a),BigInt(b)],add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],eq=(x,y)=>x[0]*y[1]===y[0]*x[1],lt=(x,y)=>x[0]*y[1]<y[0]*x[1],sum=x=>x.reduce(add,F(0)),dot=(x,y)=>sum(x.map((v,i)=>mul(v,y[i])));let n=0;const ck=b=>{if(!b)throw Error("bad "+n);n++};
const py=(a,b)=>[F(b*b-a*a,b*b+a*a),F(2*a*b,b*b+a*a)];
for(let a=1;a<=7;a++)for(let b=1;b<=6;b++)for(let c=1;c<=5;c++)for(let d=1;d<=4;d++){
 const [x,sx]=py(a,a+b),[y,sy]=py(b,b+c),[z,sz]=py(c,c+d),[w,sw]=py(d,d+a);
 const v1=[F(1),F(0),F(0)],v2=[y,sy,F(0)],v0=[x,F(0),sx],v3=[mul(z,y),mul(z,sy),neg(sz)],np=[sy,neg(y),F(0)],v4=v3.map((q,i)=>sub(mul(w,q),mul(sw,np[i])));
 ck(eq(dot(v0,v2),mul(x,y)));ck(eq(dot(v1,v3),mul(y,z)));ck(eq(dot(v2,v4),mul(z,w)));
 const H03=dot(v0,v3),H14=dot(v1,v4),H04=dot(v0,v4);
 ck(eq(H03,sub(mul(mul(x,y),z),mul(sx,sz))));ck(eq(H14,sub(mul(mul(y,z),w),mul(sy,sw))));
 ck(eq(H04,sub(mul(w,H03),mul(mul(x,sy),sw))));ck(eq(H04,sub(mul(x,H14),mul(mul(w,sx),sz))));
 ck(lt(H04,mul(w,H03)));ck(lt(H04,mul(x,H14)));
}
console.log("PASS",n);
