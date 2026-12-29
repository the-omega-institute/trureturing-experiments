const ok=(x,m)=>{if(!x)throw Error(m)};const mod=(a,n)=>((a%n)+n)%n;
let panels=0,rels=0,jacobi=0,assoc=0,tame=0,varcheck=0,quot=0,counts=0;
let seed=25;const rand=n=>{seed=(seed*48271)%2147483647;return seed%n};
for(const p of [7,11])for(const a of [2,3])for(const branch of [1,2,3])
for(const V of [...new Set([0,1,p-1])]) {
 if((branch===2||branch===1&&a===2)&&V!==0)continue;
 const m=p**(a-1),E=p**Math.max(a-1,2),zero=()=>Array(6).fill(0), e=i=>zero().map((_,j)=>Number(i===j)),eq=(x,y)=>x.every((v,i)=>v===y[i]);
 const mk=S=>{
   function red(x){x=x.slice();x[0]=mod(x[0],m);let j=mod(x[1],p),k=(x[1]-j)/p;x[1]=j;x[3]+=k*V;x[5]+=k*S;j=mod(x[2],p);k=(x[2]-j)/p;x[2]=j;if(branch===1)x[5]+=k*V;for(let i=3;i<6;i++)x[i]=mod(x[i],p);return x}
   const add=(x,y)=>red(x.map((v,i)=>v+y[i])),sc=(k,x)=>red(x.map(v=>k*v));
   function br(x,y){let z=zero();const b=(i,j)=>mod(x[i]*y[j]-x[j]*y[i],E);z[2]=b(0,1);z[3]=b(0,2);z[4]=b(1,2);z[5]=branch===1?b(0,3):branch===2?b(1,3)+b(0,4):b(1,4);return red(z)}
   const inv=n=>{for(let i=1;i<E;i++)if(i*n%E===1)return i;throw Error("inv")};
   const h=inv(2),t=inv(12),s=inv(24);
   function mul(x,y){const c=br(x,y),xc=br(x,c),yc=br(y,c);return add(add(add(x,y),sc(h,c)),add(sc(t,add(xc,sc(-1,yc))),sc(-s,br(y,xc))))}
   const comm=(x,y)=>mul(mul(mul(x,y),sc(-1,x)),sc(-1,y));
   return{red,add,sc,br,mul,comm}
 };
 const r=mk(0);
 for(const S of branch===1?[0,1,p-1]:[0]){
  panels++;const f=mk(S),{red,add,sc,br,mul,comm}=f;
  let x=e(0),y=e(1),c=e(2),u=e(3),v=e(4),z=e(5);
  ok(eq(sc(m,x),zero()),"mx");ok(eq(sc(p,y),add(sc(V,u),sc(S,z))),"py");
  ok(eq(sc(p,c),branch===1?sc(V,z):zero()),"pc");rels+=3;
  const b0=comm(x,y),b1=comm(x,b0),b2=comm(y,b0);
  ok(eq(comm(x,b1),branch===1?z:zero()),"top1");ok(eq(comm(y,b1),branch===2?z:zero()),"top2");ok(eq(comm(x,b2),branch===2?z:zero()),"top3");ok(eq(comm(y,b2),branch===3?z:zero()),"top4");rels+=4;
  const basis=Array.from({length:6},(_,i)=>e(i));
  for(const A of basis)for(const B of basis)for(const C of basis){ok(eq(add(add(br(A,br(B,C)),br(B,br(C,A))),br(C,br(A,B))),zero()),"Jacobi");jacobi++}
  const point=()=>[rand(m),rand(p),rand(p),rand(p),rand(p),rand(p)];
  for(let k=0;k<160;k++){let A=point(),B=point(),C=point();ok(eq(mul(mul(A,B),C),mul(A,mul(B,C))),"BCH");assoc++;
    let G=mul(A,B),H=r.mul(A,B);ok(G.slice(0,5).every((v,i)=>v===H[i]),"quotient");quot++;
    ok(mod(G[5]-H[5],p)===mod(S*Math.floor((A[1]+B[1])/p),p),"carry");varcheck++;
    for(let rr of [1,2,p-1]){let R=1;for(let k=0;k<E/p;k++)R=mod(R*rr,E);let T=R*R%E,U=T*R%E;const act=g=>red([g[0],g[1]*R,g[2]*R,g[3]*R,g[4]*T,g[5]*(branch===1?R:branch===2?T:U)]);ok(eq(act(mul(A,B)),mul(act(A),act(B))),"tame");tame++}
  }
 }
}
for(const p of [7,11,13,17,19])for(const a of [2,3,4]){let c1=(a===2?p**2:p**3)*p,c2=p**2*p,c3=p**3*p;ok(c1+c2+c3===(a===2?2*p**3+p**4:p**3+2*p**4),"count");counts++}
console.log(JSON.stringify({status:"PASS",panels,rels,jacobi,assoc,tame,varcheck,quot,counts}));
