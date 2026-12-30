const F=(a,b=1)=>[BigInt(a),BigInt(b)],add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],div=(x,y)=>[x[0]*y[1],x[1]*y[0]],eq=(x,y)=>x[0]*y[1]===y[0]*x[1],sum=x=>x.reduce(add,F(0));let n=0;const ck=b=>{if(!b)throw Error("bad "+n);n++};
for(let a=1;a<=12;a++)for(let b=1;b<=10;b++)for(let s=3;s<=7;s++){
 const del=Array.from({length:s},(_,i)=>F(a+b*i)),Q=del.map((_,i)=>sum(del.slice(0,i+1)));
 const B=Q.map((q,i)=>Q.map((r,j)=>Q[Math.min(i,j)])),R=Q.map((_,i)=>Q.map((_,j)=>i===j?add(div(F(1),del[i]),i+1<s?div(F(1),del[i+1]):F(0)):Math.abs(i-j)===1?neg(div(F(1),del[Math.max(i,j)])):F(0)));
 for(let i=0;i<s;i++)for(let j=0;j<s;j++)ck(eq(sum(B[i].map((q,k)=>mul(q,R[k][j]))),F(i===j?1:0)));
 for(let l=0;l<s;l++)for(let r=l;r<s;r++){
  const y=Q.map((_,i)=>i>=l&&i<=r?F((i-l)%2?-1:1):F(0)),x=R.map(row=>sum(row.map((q,i)=>mul(q,y[i]))));
  // x on block has same alternating signs, neighbors opposite, rest zero; choose D_i=y_i/x_i>0 on block, T has y-kernel.
  for(let i=0;i<s;i++){if(i<l-1||i>r+1)ck(x[i][0]===0n);else ck(x[i][0]!==0n);if(i>=l&&i<=r)ck(x[i][0]*y[i][0]>0n);if(i===l-1)ck(x[i][0]*y[l][0]<0n);if(i===r+1)ck(x[i][0]*y[r][0]<0n);}
  const A=B.map((row,i)=>row.map((q,j)=>i===j&&i>=l&&i<=r?sub(q,div(y[i],x[i])):q));for(let i=0;i<s;i++)ck(eq(sum(A[i].map((q,j)=>mul(q,x[j]))),F(0)));
 }
}
console.log("PASS",n);
