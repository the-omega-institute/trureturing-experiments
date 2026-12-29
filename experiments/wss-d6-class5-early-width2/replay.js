const ok=(x,m)=>{if(!x)throw Error(m)},mod=(a,n)=>((a%n)+n)%n,eq=(a,b)=>a.every((v,i)=>v===b[i]);
let panels=0,rel=0,jacobi=0,assoc=0,tame=0,carry=0,twist=0,census=0;let seed=57;const rand=n=>{seed=(seed*48271)%2147483647;return seed%n};
for(let p of [7,11])for(let a of [2,3]){
 const m=p**(a-1),E=p**Math.max(a-1,3),inv=n=>{for(let i=1;i<E;i++)if(mod(i*n,E)===1)return i;throw Error("inv")};
 const fac=n=>{let r=1;for(let i=1;i<=n;i++)r*=i;return r},wadd=(P,Q,s=1)=>{let R=new Map(P);for(let[w,c]of Q)R.set(w,mod((R.get(w)||0)+s*c,E));return R},wmul=(P,Q)=>{let R=new Map;for(let[a,c]of P)for(let[b,d]of Q)if(a.length+b.length<=5){let w=a+b;R.set(w,mod((R.get(w)||0)+c*d,E))}return R};
 let t=new Map;for(let i=0;i<=5;i++)for(let j=0;i+j<=5;j++)if(i+j)t.set("x".repeat(i)+"y".repeat(j),inv(fac(i)*fac(j)));
 let q=new Map,tj=t;for(let j=1;j<=5;j++){q=wadd(q,tj,(j%2?1:-1)*inv(j));tj=wmul(tj,t)}
 const terms=[...q].filter(([w,c])=>w.length>=2&&c).map(([w,c])=>[w,mod(c*inv(w.length),E)]);
 for(let i of [1,2,3])for(let Q of [0,1])for(let V of [0,1,p-1])for(let S of i===1?[0,1,p-1]:[0])for(let H of Q&&i<3?[0,1,p-1]:[0]){
  const P=1-Q;if(i===2&&V!==0)continue;if(i===1&&(a===2&&(V||S)||Q&&mod(V*H+S,p)))continue;
  const aa=Number(i===1),bb=Number(i===2),dd=Number(i===3),h2=i===1&&Q?H:0,h3=i===2&&Q?H:0;
  const zero=()=>Array(7).fill(0),e=i=>zero().map((_,j)=>Number(i===j));
  function build(T){
   const red=g=>{g=g.slice();g[0]=mod(g[0],m);
    let r=mod(g[1],p),k=(g[1]-r)/p;g[1]=r;g[3]+=k*V;if(i===1){g[5]+=k*S;g[6]+=k*T}
    r=mod(g[2],p);k=(g[2]-r)/p;g[2]=r;if(i===1){g[5]+=k*V;g[6]+=k*S*P}
    r=mod(g[3],p);k=(g[3]-r)/p;g[3]=r;if(i===1)g[6]+=k*V*P;
    r=mod(g[4],p);k=(g[4]-r)/p;g[4]=r;if(i===1)g[6]+=k*V*Q;
    g[5]=mod(g[5],p);g[6]=mod(g[6],p);return g};
   const add=(x,y)=>red(x.map((v,i)=>v+y[i])),sc=(k,x)=>red(x.map(v=>k*v));
   function br(x,y){let z=zero(),b=(i,j)=>mod(x[i]*y[j]-x[j]*y[i],E);
    z[2]=b(0,1);z[3]=b(0,2);z[4]=b(1,2);z[5]=aa*b(0,3)+bb*(b(1,3)+b(0,4))+dd*b(1,4);z[6]=h2*(b(1,3)+b(0,4))+h3*b(1,4)+P*b(0,5)+Q*b(1,5)+(bb*P-aa*Q)*b(2,3)+(dd*P-bb*Q)*b(2,4);return red(z)}
   function mul(x,y){let r=add(x,y);for(const[w,c]of terms){let d=w[0]==="x"?x:y;for(let j=1;j<w.length;j++)d=br(d,w[j]==="x"?x:y);r=add(r,sc(c,d))}return r}
   const comm=(x,y)=>mul(mul(mul(x,y),sc(-1,x)),sc(-1,y));return{red,add,sc,br,mul,comm}
  }
  let r0=build(0);
  for(let T of i===1&&P?[0,1,p-1]:[0]){
   panels++;let f=build(T),{red,add,sc,br,mul,comm}=f,[x,y,c,u,v,z,w]=Array.from({length:7},(_,j)=>e(j));
   ok(eq(sc(m,x),zero()),"mx");ok(eq(sc(p,y),add(sc(V,u),i===1?add(sc(S,z),sc(T,w)):zero())),"py");ok(eq(sc(p,c),i===1?add(sc(V,z),sc(S*P,w)):zero()),"pc");rel+=3;
   let cg=comm(x,y),ug=comm(x,cg),vg=comm(y,cg),zg=i===1?comm(x,ug):i===2?comm(y,ug):comm(y,vg);ok(eq(comm(x,zg),sc(P,w))&&eq(comm(y,zg),sc(Q,w)),"top");rel+=2;
   ok(eq(comm(cg,ug),sc(bb*P-aa*Q,w))&&eq(comm(cg,vg),sc(dd*P-bb*Q,w)),"cross");rel+=2;
   let basis=Array.from({length:7},(_,i)=>e(i));for(let A of basis)for(let B of basis)for(let C of basis){ok(eq(add(add(br(A,br(B,C)),br(B,br(C,A))),br(C,br(A,B))),zero()),"Jacobi");jacobi++}
   // Relations represented as raw vectors: ensure bracket independent of the representatives.
   let raw=[],mx=e(0).map(v=>m*v);raw.push(mx);
   let py=e(1).map(v=>p*v);py[3]-=V;if(i===1){py[5]-=S;py[6]-=T}raw.push(py);
   let pc=e(2).map(v=>p*v);if(i===1){pc[5]-=V;pc[6]-=S*P}raw.push(pc);
   let pu=e(3).map(v=>p*v),pv=e(4).map(v=>p*v);if(i===1){pu[6]-=V*P;pv[6]-=V*Q}raw.push(pu,pv,e(5).map(v=>p*v),e(6).map(v=>p*v));
   for(let R of raw)for(let B of basis)ok(eq(red(R),zero())&&eq(br(R,B),zero()),"bilinear relations");
   const pt=()=>[rand(m),rand(p),rand(p),rand(p),rand(p),rand(p),rand(p)];
   for(let j=0;j<30;j++){let A=pt(),B=pt(),C=pt(),G=mul(A,B);ok(eq(mul(G,C),mul(A,mul(B,C))),"assoc");assoc++;
    let R=1;for(let n=0;n<E/p;n++)R=mod(R*2,E);let pw=n=>{let s=1;for(let k=0;k<n;k++)s=mod(s*R,E);return s};let act=g=>red([g[0],g[1]*R,g[2]*R,g[3]*R,g[4]*pw(2),g[5]*pw(i),g[6]*pw(i+Q)]);ok(eq(act(G),mul(act(A),act(B))),"tame");tame++;
    let G0=r0.mul(A,B);ok(G.every((v,j)=>j===6||v===G0[j])&&mod(G[6]-G0[6],p)===mod(T*Math.floor((A[1]+B[1])/p),p),"T carry");carry++;
    if(i===1&&P){let da=rand(p),db=rand(p),A1=A.slice(),B1=B.slice();A1[3]=mod(A1[3]+da,p);B1[3]=mod(B1[3]+db,p);let G1=mul(A1,B1);ok(mod(G1[5]-G[5],p)===mod(inv(2)*(A[0]*db-B[0]*da),p),"S twist");twist++;}
   }
  }
 }
 let early=[0,0,0,0,0,0];for(let V=0;V<p;V++)for(let S=0;S<p;S++){if(a===2&&V!==0)continue;const fields=p*p;if(a>=3||S===0){early[0]+=fields*p;for(let H=0;H<p;H++)if(mod(V*H+S,p)===0)early[1]+=fields*p;}}
 early[2]=p**4;early[3]=p**5;early[4]=early[5]=p**5;
 ok(early[0]===(a===2?p**3:p**5)&&early[1]===(a===2?p**4:p**5),"i1 census");
 let total=early.reduce((a,b)=>a+b,0)+p**4+p**5;ok(total===(a===2?p**3+3*p**4+4*p**5:2*p**4+6*p**5),"count");census++;
}
console.log(JSON.stringify({status:"PASS",panels,rel,jacobi,assoc,tame,carry,twist,census}));
