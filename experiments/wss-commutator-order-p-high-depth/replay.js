const assert=x=>{if(!x)throw Error("assert")};const mod=(x,n)=>((x%n)+n)%n;function pow(a,b,n){let r=1n;for(;b;b>>=1n,a=a*a%n)if(b&1n)r=r*a%n;return r}
let presentations=0,assoc=0,tame=0,relations=0,scalar=0,cochains=0;
for(let p of [3,7,11])for(let e=2;e<=4;e++)for(let a=1;a<=2;a++){
 const m=p**a,P=p**e,Pp=P*p,q=p-1,eq=(x,y)=>x.every((z,i)=>z===y[i]),id=[0,0,0],X=[1,0,0],Y=[0,1,0],C=[0,0,1];
 for(let B=1;B<p;B++)for(let T=0;T<p;T++){
  const sol=Array.from({length:p},(_,k)=>k).filter(k=>mod(q*B+k*T,p)===0);assert(T===0?sol.length===0:sol.length===1&&mod(sol[0]*T,p)===B);scalar++;
 }
 for(let k=1;k<p;k++){
  presentations++;
  const mul=(g,h)=>[mod(g[0]+h[0],m),mod(g[1]+h[1],P),mod(g[2]+h[2]-g[1]*h[0]+k*Math.floor((g[1]+h[1])/P),p)];
  function gp(g,n){let z=id;for(;n;n=Math.floor(n/2),g=mul(g,g))if(n%2)z=mul(z,g);return z}
  assert(eq(gp(X,m),id)&&eq(gp(C,p),id)&&eq(gp(Y,P),gp(C,k))&&eq(gp(Y,Pp),id)&&!eq(gp(Y,P),id));assert(eq(mul(X,Y),mul(mul(Y,X),C)));relations+=6;
  let pts=[id,X,Y,C,[m-1,P-1,p-1],[0,P-1,0],[m-1,0,0]];for(let j=0;j<40;j++)pts.push([mod(j*17+5,m),mod(j*j*73+11,P),mod(j*j+j,p)]);
  for(let j=0;j<pts.length;j++)for(let l=0;l<pts.length;l++){let g=pts[j],h=pts[l],z=pts[(j*7+l*13)%pts.length];assert(eq(mul(mul(g,h),z),mul(g,mul(h,z))));assoc++;}
  for(let r=1;r<p;r++){let chi=Number(pow(BigInt(r),BigInt(P),BigInt(Pp)));assert(Number(pow(BigInt(chi),BigInt(q),BigInt(Pp)))===1);let act=g=>[g[0],mod(chi*g[1],P),mod(chi*g[2]+k*Math.floor(chi*g[1]/P),p)];for(let j=0;j<pts.length;j++)for(let l=0;l<pts.length;l+=3){assert(eq(act(mul(pts[j],pts[l])),mul(act(pts[j]),act(pts[l]))));tame++}}
 }
 for(let T=0;T<p;T++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let j=0;j<5;j++){
  let u=mod(Pp-1-j*37,Pp),v=mod(P-1+j*31,Pp),w=mod(u+v,Pp),d=mod(b+c,p);
  let A=u+(P/p)*T*b,B=v+(P/p)*T*c,C=w+(P/p)*T*d;
  assert((A+B-C)%P===0);assert(mod((A+B-C)/P,p)===mod(T*Math.floor((b+c)/p),p));cochains++;
 }
}
console.log(JSON.stringify({presentations,assoc,tame,relations,scalar,cochains}));
