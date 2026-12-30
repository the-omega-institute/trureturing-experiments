let n=0;const ck=b=>{if(!b)throw Error("bad "+n);n++};
const F=(a,b=1)=>[BigInt(a),BigInt(b)],add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],div=(x,y)=>[x[0]*y[1],x[1]*y[0]],eq=(x,y)=>x[0]*y[1]===y[0]*x[1],lt=(x,y)=>x[0]*y[1]<y[0]*x[1],sum=x=>x.reduce(add,F(0)),dot=(x,y)=>sum(x.map((v,i)=>mul(v,y[i])));
for(let a=1;a<=12;a++)for(let b=1;b<=10;b++)for(let c=1;c<=8;c++){
 const Q=[a,a+b,a+b+c,a+b+2*c].map(x=>F(x)),inc=Q.map((q,i)=>i?sub(q,Q[i-1]):q);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)ck(eq(sum(inc.slice(0,Math.min(i,j)+1)),Q[Math.min(i,j)]));
 ck(inc.every(x=>x[0]>0n));
 const unit=(x)=>[F(1-x*x,1+x*x),F(2*x,1+x*x)]; // use rational Pythagorean in (0,1) parametrization below
 const py=(x,y)=>[F(y*y-x*x,y*y+x*x),F(2*x*y,y*y+x*x)];
 const [A,so]=py(a,a+b),[B,sb]=py(b,b+c),[D,sd]=py(c,c+a);
 let vb=[F(1),F(0),F(0)],vk=[B,sb,F(0)],vo=[A,F(0),so],vj=[mul(D,B),mul(D,sb),sd];
 ck(eq(dot(vo,vk),mul(A,B)));ck(eq(dot(vb,vj),mul(B,D)));
 ck(lt(mul(mul(A,B),D),dot(vo,vj)));
 let vm=[mul(D,B),mul(D,sb),neg(sd)];ck(lt(dot(vo,vm),mul(mul(A,B),D)));
 // if c vector has nonnegative n projection, epsilon=- cannot give positive Markov residual.
 let nc=F(a,a+b);ck(lt(mul(neg(sd),nc),F(0)));
 // case I exact Markov ratio identity, signs independent of norms
 let E=F(a,a+b),X=F(c,c+b);ck(lt(mul(mul(A,B),E),add(mul(mul(A,B),E),mul(so,X))));
}
console.log("PASS",n);
