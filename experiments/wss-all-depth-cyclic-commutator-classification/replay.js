const assert=x=>{if(!x)throw Error("assert")};const mod=(x,n)=>((x%n)+n)%n,eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];function pow(a,b,n){let r=1n;for(;b;b>>=1n,a=a*a%n)if(b&1n)r=r*a%n;return r}function inv(a,n){for(let x=1n;x<n;x++)if(a*x%n===1n)return x;throw Error('inv')}
let groups=0,assoc=0,relations=0,autos=0,tame=0,classes=0,scalars=0,counts=0;
for(let p of [3n,7n,11n])for(let e=1n;e<=3n;e++)for(let j=1n;j<=3n;j++){
 if(e===1n&&j===1n)continue;let P=p**e,R=p**j,N=P*R,m=R,q=p-1n;
 for(let k of [1n,p-1n,mod(p+1n,R)]){if(k%p===0n)continue;groups++;let u=inv(k,R),r=1n+P*u;
  assert(pow(r,R,N)===1n&&pow(r,R/p,N)!==1n);
  let mul=(g,h)=>[mod(g[0]+pow(r,g[1],N)*h[0],N),mod(g[1]+h[1],m)],id=[0n,0n],X=[0n,1n],Y=[1n,0n],C=[P*u,0n];
  function gp(g,n){let z=id;for(;n;n>>=1n,g=mul(g,g))if(n&1n)z=mul(z,g);return z}
  assert(eq(gp(X,m),id)&&eq(gp(Y,N),id)&&eq(gp(C,R),id)&&eq(gp(Y,P),gp(C,k))&&eq(mul(X,Y),mul(mul(C,Y),X)));relations+=5;
  let pts=[id,X,Y,C,[N-1n,m-1n]];for(let z=0n;z<15n;z++)pts.push([mod(z*z+17n,N),mod(z*13n+5n,m)]);
  for(let a=0;a<pts.length;a++)for(let b=0;b<pts.length;b++){let g=pts[a],h=pts[b],z=pts[(a*3+b*7)%pts.length];assert(eq(mul(mul(g,h),z),mul(g,mul(h,z))));assoc++}
  let l=1n,depth=1n;while(p**(e*l)<N){l++;depth++;}assert(depth===1n+(j+e-1n)/e);classes++;
  for(let s=0n;s<(R<50n?R:50n);s++){
   let h=1n+P*u*s,auto=g=>[mod(h*g[0],N),g[1]],y1=auto(Y),c1=auto(C);
   assert(eq(gp(y1,P),gp(c1,k))&&eq(mul(X,y1),mul(mul(c1,y1),X)));autos+=2;
  }
  for(let t=1n;t<p;t++){let chi=pow(t,N/p,N),act=g=>[mod(chi*g[0],N),g[1]];assert(pow(chi,q,N)===1n);for(let a=0;a<pts.length;a++)for(let b=0;b<pts.length;b+=3){assert(eq(act(mul(pts[a],pts[b])),mul(act(pts[a]),act(pts[b]))));tame++;}}
 }
 for(let B=1n;B<p;B++){
  let count=0n;if(e>=2n){for(let T=1n;T<p;T++)for(let k=1n;k<R;k++)if(mod(k*T-B,p)===0n)count++;assert(count===R/p*(p-1n));}
  else{for(let b=1n;b<p;b++)if(b!==B)for(let k=1n;k<R;k++)if(mod(k*b-b+B,p)===0n)count++;assert(count===R/p*(p-2n));}
  scalars++;assert(p*count===(e>=2n?R*(p-1n):R*(p-2n)));counts++;
 }
}
console.log(JSON.stringify({groups,assoc,relations,autos,tame,classes,scalars,counts}));
