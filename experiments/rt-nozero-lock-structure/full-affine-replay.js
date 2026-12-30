let checks=0;function ck(b){if(!b)throw Error("bad "+checks);checks++}
const eq=(a,b)=>a[0]*b[1]===a[1]*b[0],mul=(a,b)=>[a[0]*b[0],a[1]*b[1]];
for(let a=1n;a<=12n;a++)for(let b=1n;b<=9n;b++)for(let c=1n;c<=8n;c++){
  const A=[[1n,0n,0n],[1n,a,0n],[1n,b,c]],dot=(x,y)=>x.reduce((z,v,i)=>z+v*y[i],0n),v=[1n,b,-a],w=[1n,c,b];
  const q=A.map(x=>dot(x,v)),r=A.map(x=>dot(x,w));ck(a*c>0n);
  ck(q.every((x,i)=>x*r[0]===r[i]*q[0])===v.every((x,i)=>x===w[i]));
  const m=a+b,n=b+c,p=A.map(x=>m*dot(x,v)),z=A.map(x=>n*dot(x,v));ck(p.every((x,i)=>n*x===m*z[i]));
  const T=[97n,100n],h0=a,h1=a+b,h2=a+b+c;
  const C01=mul(T,[h1,h0]),C12=mul(T,[h2,h1]),C02=mul(T,[h2,h0]);ck(eq(mul(C01,C12),mul(T,C02)));
  for(const h of [h0,h1,h2]) {
    const A=mul(T,[h,h0]),B=mul(T,[h1,h0]),C=mul(T,[h,h1]);
    ck(eq(A,B)===eq(C,T));
    const D=mul(T,[h2,h]),E=mul(T,[h2,h1]),F=mul(T,[h1,h]);
    ck(eq(D,E)===eq(F,T));
  }
}
console.log("PASS",checks);
