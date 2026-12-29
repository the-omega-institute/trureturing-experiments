const assert=x=>{if(!x)throw Error("assert")};const mod=(x,n)=>((x%n)+n)%n,eq=(a,b)=>a.every((v,i)=>v===b[i]),bin=x=>x*(x-1)/2;
function pow(a,b,n){let r=1n;for(;b;b>>=1n,a=a*a%n)if(b&1n)r=r*a%n;return r}
let groups=0,assoc=0,tame=0,relations=0,cocycles=0,scalar=0,counts=0;
for(let p of [3,7,11])for(let a of [1,2]){
 let m=p**a,q=p-1;for(let k=0;k<p;k++){
  if(k&&a===1)continue;
  const make=v=>{const norm=(j,l,h,i)=>{let t=Math.floor(j/p);j=mod(j,p);l+=k*t;h+=v*t;let u=Math.floor(l/p);l=mod(l,p);h+=k*u;return [j,l,mod(h,p),mod(i,m)]};
   const mul=(g,g2)=>{let [j,l,h,i]=g,[J,L,H,I]=g2;let z=norm(J,L+i*J,H+bin(i)*J+i*L,I);return norm(j+z[0],l+z[1],h+z[2],i+I);};
   return {norm,mul};};
  let M0=make(0);
  for(let v=0;v<p;v++){
   groups++;let {norm,mul}=make(v),id=[0,0,0,0],Y=[1,0,0,0],C=[0,1,0,0],Z=[0,0,1,0],X=[0,0,0,1];const gp=(g,n)=>{let z=id;for(;n;n=Math.floor(n/2),g=mul(g,g))if(n%2)z=mul(z,g);return z};
   assert(eq(gp(X,m),id)&&eq(gp(Y,p),norm(0,k,v,0))&&eq(gp(C,p),norm(0,0,k,0))&&eq(gp(Z,p),id));assert(eq(mul(X,Y),mul(mul(C,Y),X))&&eq(mul(X,C),mul(mul(Z,C),X))&&eq(mul(Y,C),mul(C,Y)));relations+=7;
   let pts=[id,X,Y,C,Z,[p-1,p-1,p-1,m-1],[0,0,0,m-1]];for(let i=0;i<22;i++)pts.push([mod(i*i+2*i,p),mod(7*i+1,p),mod(i*i+13*i,p),mod(13*i*i+17,m)]);
   for(let i=0;i<pts.length;i++)for(let j=0;j<pts.length;j++){
    let g=pts[i],h=pts[j],r=pts[mod(i*7+j*13,pts.length)];assert(eq(mul(mul(g,h),r),mul(g,mul(h,r))));assoc++;
    let a0=[g[0],g[1],0,g[3]],b0=[h[0],h[1],0,h[3]],u=mul(a0,b0),z=M0.mul(a0,b0);
    assert(u[0]===z[0]&&u[1]===z[1]&&u[3]===z[3]&&mod(u[2]-z[2],p)===mod(v*Math.floor((g[0]+h[0])/p),p));cocycles++;
   }
   for(let r=1;r<p;r++){let chi=Number(pow(BigInt(r),BigInt(p*p),BigInt(p**3)));assert(Number(pow(BigInt(chi),BigInt(q),BigInt(p**3)))===1);
    let act=g=>norm(chi*g[0],chi*g[1],chi*g[2],g[3]);for(let i=0;i<pts.length;i++)for(let j=0;j<pts.length;j+=4){assert(eq(act(mul(pts[i],pts[j])),mul(act(pts[i]),act(pts[j]))));tame++;}
   }
  }
 }
 for(let b=1;b<p;b++)for(let o=0;o<p;o++){let sol=Array.from({length:p},(_,v)=>v).filter(v=>mod(o+v*q*b,p)===0);assert(sol.length===1);scalar++}
 let psi=p*p*(a===1?1:p-1),psi2=p===3?p**3:p*p,total=p+p*(p-1)+psi+psi2;
 assert(total===(p===3?(a===1?5*p*p:2*p**3):(a===1?3*p*p:p*p*(p+1))));counts++;
}
console.log(JSON.stringify({groups,assoc,tame,relations,cocycles,scalar,counts}));
