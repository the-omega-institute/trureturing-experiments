const Q=(a,b=1)=>[BigInt(a),BigInt(b)],add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],sub=(x,y)=>add(x,[-y[0],y[1]]),mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],eq=(x,y)=>x[0]*y[1]===y[0]*x[1],sq=x=>mul(x,x),lt=(x,y)=>x[0]*y[1]<y[0]*x[1];let n=0;const ck=(x,y)=>{if(!eq(x,y))throw Error("failed "+n);n++};
for(let i=1;i<=30;i++)for(let j=1;j<=30;j++)for(let k=0;k<=30;k++){let u=Q(i,7),v=Q(j,9),x=Q(k,11);ck(sub(mul(add(sq(x),sq(u)),add(sq(x),sq(v))),sq(add(sq(x),mul(u,v)))),mul(sq(x),sq(sub(u,v))));}
for(let p=0;p<=10;p++)for(let q=0;q<=10;q++)for(let r=0;r<=10;r++){let P=Q(p,10),Q0=Q(q,10),R=Q(r,10);if(eq(P,add(Q0,R))&&eq(R,add(P,Q0))){ck(Q0,Q(0));ck(P,R);if(lt(Q(2),add(add(P,Q0),R)))throw Error("outer");if(eq(add(add(P,Q0),R),Q(2)))ck(P,Q(1));}}
for(let t=1;t<100;t++){let T=Q(t,100),d=sub(Q(1),T);for(let z=1;z<10;z++){let h=Q(z,20),C=sub(Q(1),mul(d,h));let D=[sub(sq(C),T)[0]*T[1]*d[1],sub(sq(C),T)[1]*T[0]*d[0]];ck(mul(h,add(Q(1),C)),sub(Q(1),mul(T,D)));}}
console.log("PASS",n);
