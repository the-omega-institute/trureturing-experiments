const ok=(x,m)=>{if(!x)throw Error(m)},mod=(a,p)=>((a%p)+p)%p;
let panels=0,rels=0,jacobi=0,assoc=0,tame=0,quot=0,counts=0,pureX=0;let seed=57;const rand=n=>{seed=(seed*48271)%2147483647;return seed%n};
for(const p of [7,11,13]) {
 const inv=n=>{for(let i=1;i<p;i++)if(mod(i*n,p)===1)return i;throw Error("inv")};
 // Exact associative free-word BCH through degree five over Fp, followed by
 // left Dynkin-Specht-Wever projection divided by homogeneous degree.
 const fac=n=>{let r=1;for(let i=1;i<=n;i++)r*=i;return r};
 const wordAdd=(P,Q,s=1)=>{let R=new Map(P);for(const [w,c]of Q)R.set(w,mod((R.get(w)||0)+s*c,p));return R};
 const wordMul=(P,Q)=>{let R=new Map;for(const [a,c]of P)for(const[b,d]of Q)if(a.length+b.length<=5){let w=a+b;R.set(w,mod((R.get(w)||0)+c*d,p))}return R};
 let t=new Map;for(let i=0;i<=5;i++)for(let j=0;i+j<=5;j++)if(i+j)t.set('x'.repeat(i)+'y'.repeat(j),inv(fac(i)*fac(j)));
 let q=new Map,tj=t;for(let j=1;j<=5;j++){q=wordAdd(q,tj,(j%2?1:-1)*inv(j));tj=wordMul(tj,t)}
 const terms=[...q].filter(([w,c])=>w.length>=2&&c).map(([w,c])=>[w,mod(c*inv(w.length),p)]);
 for(const a of [2,3])for(const X of [true,false])for(const H of X?[0,1,p-1]:[0]){
  panels++;const m=p**(a-1),zero=()=>Array(6).fill(0),e=i=>zero().map((_,j)=>Number(i===j)),eq=(x,y)=>x.every((v,i)=>v===y[i]),red=x=>x.map((v,i)=>mod(v,i===0?m:p)),add=(x,y)=>red(x.map((v,i)=>v+y[i])),sc=(k,x)=>red(x.map(v=>k*v));
  function br(x,y){let z=zero();const b=(i,j)=>mod(x[i]*y[j]-x[j]*y[i],p);z[2]=b(0,1);if(X){z[3]=b(0,2);z[4]=b(0,3);z[5]=H*b(1,2)+b(1,4)-b(2,3)}else{z[3]=b(1,2);z[4]=b(1,3);z[5]=b(0,4)+b(2,3)}return red(z)}
  function mul(x,y){let r=add(x,y);for(const[w,c]of terms){let d=w[0]==='x'?x:y;for(let j=1;j<w.length;j++)d=br(d,w[j]==='x'?x:y);r=add(r,sc(c,d))}return r}
  const comm=(x,y)=>mul(mul(mul(x,y),sc(-1,x)),sc(-1,y));
  const basis=Array.from({length:6},(_,i)=>e(i));let[x,y,c,u,z,w]=basis;
  for(const A of basis)for(const B of basis)for(const C of basis){ok(eq(add(add(br(A,br(B,C)),br(B,br(C,A))),br(C,br(A,B))),zero()),"Jacobi");jacobi++}
  let cg=comm(x,y),ug=X?comm(x,cg):comm(y,cg),zg=X?comm(x,ug):comm(y,ug);
  ok(eq(X?comm(y,zg):comm(x,zg),w),"top");ok(eq(comm(cg,ug),sc(X?-1:1,w)),"cross");ok(eq(X?comm(x,zg):comm(y,zg),zero()),"other top");ok(eq(X?br(y,c):br(x,c),X?sc(H,w):zero()),"short Lie bracket");ok((X?comm(y,cg):comm(x,cg)).slice(0,5).every(v=>v===0),"short group central");rels+=5;
  const point=()=>[rand(m),rand(p),rand(p),rand(p),rand(p),rand(p)];
  for(let k=0;k<100;k++){let A=point(),B=point(),C=point();ok(eq(mul(A,zero()),A)&&eq(mul(A,sc(-1,A)),zero()),"unit inverse");ok(eq(mul(mul(A,B),C),mul(A,mul(B,C))),"BCH assoc");assoc++;
   let G=mul(A,B),A0=A.slice(),B0=B.slice();A0[5]=0;B0[5]=0;ok(mul(A0,B0).slice(0,5).every((v,i)=>v===G[i]),"quotient");quot++;
   for(let r of [1,2,p-1]){let r2=r*r%p,r3=r2*r%p;const act=g=>red([g[0],g[1]*r,g[2]*r,g[3]*(X?r:r2),g[4]*(X?r:r3),g[5]*(X?r2:r3)]);ok(eq(act(G),mul(act(A),act(B))),"tame");tame++}
  }
 }
 // Exact p T carry for pure X d5: V2,V3 shorter coefficients only.
 for(let V2=0;V2<p;V2++)for(let V3=0;V3<p;V3++){
  let f=[0,p,p*(p-1)/2,p*(p-1)*(p-2)/6,p*(p-1)*(p-2)*(p-3)/24];
  for(let i=0;i<5;i++){let r=mod(f[i],p),q=(f[i]-r)/p;f[i]=r;if(i+2<5)f[i+2]+=q*V2;if(i+3<5)f[i+3]+=q*V3}
  ok(f.every(v=>!v)===(V2===0&&V3===0),"pure X");pureX++;
 }
 for(let a=2;a<=5;a++){let e=p**(Math.min(a-1,3)+1),c=a>=5?p**4*(p-2):0,k4=a===2?2*p**3+p**4:p**3+2*p**4,k5=a===2?p**2+p**3+2*p**4:p**3+3*p**4;ok(e+c+k4+k5===(a===2?2*p**2+3*p**3+3*p**4:a===3?3*p**3+5*p**4:a===4?2*p**3+6*p**4:2*p**3+(p+4)*p**4),"count");counts++}
}
console.log(JSON.stringify({status:"PASS",panels,rels,jacobi,assoc,tame,quot,pureX,counts}));
