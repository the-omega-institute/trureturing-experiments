const assert=x=>{if(!x)throw Error("assert")};const mod=(x,n)=>((x%n)+n)%n,eq=(a,b)=>a.every((x,i)=>x===b[i]);function pow(a,b,n){let r=1n;for(;b;b>>=1n,a=a*a%n)if(b&1n)r=r*a%n;return r}
let groups=0,assoc=0,tame=0,reduction=0,relations=0,scalars=0,counts=0;
for(let p of [3,7,11])for(let j=1;j<=3;j++)for(let e=j;e<=3;e++){if(e===1)continue;const P=p**e,R=p**j,m=p**j,N=P*R,q=p-1;
 for(let T=1;T<p;T++)for(let B=1;B<p;B++){let hit=0;for(let k=0;k<R;k++)if(mod(k*T-B,p)===0)hit++;assert(hit===p**(j-1));scalars++}
 for(let k of [1,p-1,mod(p+1,R),R-1]){groups++;
  const make=(r,k0)=>(a,b)=>[mod(a[0]+b[0],m),mod(a[1]+b[1],P),mod(a[2]+b[2]-a[1]*b[0]+k0*Math.floor((a[1]+b[1])/P),r)];
  let mul=make(R,k),red=make(p,mod(k,p)),proj=a=>[a[0],a[1],mod(a[2],p)],id=[0,0,0],X=[1,0,0],Y=[0,1,0],C=[0,0,1];
  const gp=(g,n)=>{let z=id;for(;n;n=Math.floor(n/2),g=mul(g,g))if(n%2)z=mul(z,g);return z};
  assert(eq(gp(X,m),id)&&eq(gp(C,R),id)&&eq(gp(Y,P),gp(C,k))&&eq(mul(X,Y),mul(mul(C,Y),X)));relations+=4;
  let pts=[id,X,Y,C,[m-1,P-1,R-1],[0,P-1,0]];for(let i=0;i<20;i++)pts.push([mod(i*i+7,m),mod(i*13+i*i+9,P),mod(3*i*i+11,R)]);
  for(let i=0;i<pts.length;i++)for(let l=0;l<pts.length;l++){let a=pts[i],b=pts[l],c=pts[mod(i*3+l*7,pts.length)];assert(eq(mul(mul(a,b),c),mul(a,mul(b,c))));assoc++;
   assert(eq(proj(mul(a,b)),red(proj(a),proj(b))));reduction++;}
  for(let r=1;r<p;r++){let chi=Number(pow(BigInt(r),BigInt(N/p),BigInt(N)));assert(Number(pow(BigInt(chi),BigInt(q),BigInt(N)))===1);const act=a=>[a[0],mod(chi*a[1],P),mod(chi*a[2]+k*Math.floor(chi*a[1]/P),R)];for(let i=0;i<pts.length;i++)for(let l=0;l<pts.length;l+=3){assert(eq(act(mul(pts[i],pts[l])),mul(act(pts[i]),act(pts[l]))));tame++}}
 }
}
for(let p of [3,7,11])for(let d=2;d<=12;d++)for(let a=2;a<=8;a++){let J=Math.min(a-1,Math.floor(d/2)),n=p;for(let j=1;j<=J;j++)n+=(p**j)*(p-1);assert(n===p**(J+1));counts++}
console.log(JSON.stringify({groups,assoc,tame,reduction,relations,scalars,counts}));
