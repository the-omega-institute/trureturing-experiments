const assert=x=>{if(!x)throw Error("assert")};const mod=(x,n)=>((x%n)+n)%n,eq=(a,b)=>a.every((x,i)=>x===b[i]),choose2=x=>x*(x-1)/2;
let groups=0,assoc=0,tame=0,relations=0,power=0,character=0;
for(let p of [3,7,11])for(let a of [1,2]){let m=p**a;
 for(let k=0;k<p;k++)for(let A=0;A<p;A++)for(let B=0;B<p;B++)if((A===0)!==(B===0)&&mod(k*B,p)===0){let u=mod(k*A,p);if(a===1&&u!==0)continue;if(k!==0){assert(A!==0&&B===0&&u!==0&&a>=2);}else assert(u===0);power++}
 for(let r=1;r<p;r++)assert(mod(r*r-r,p)===0||r!==1),character++;
 for(let w=0;w<(p===3?p:1);w++){
  groups++;const id=[0,0,0,0],X=[0,0,0,1],Y=[0,1,0,0],C=[1,0,0,0],Z=[0,0,1,0];
  // normal form c^j y^i z^l x^h
  const mul=(g,v)=>{let [j,i,l,h]=g,[J,I,L,H]=v;let J2=J+h*I,L2=L+h*choose2(I);return [mod(j+J2,p),mod(i+I,p),mod(l+L2+i*J2+w*Math.floor((h+H)/m),p),mod(h+H,m)]};
  const gp=(g,n)=>{let z=id;for(;n;n=Math.floor(n/2),g=mul(g,g))if(n%2)z=mul(z,g);return z};
  assert(eq(gp(X,m),gp(Z,w))&&eq(gp(Y,p),id)&&eq(gp(C,p),id)&&eq(gp(Z,p),id));
  assert(eq(mul(X,Y),mul(mul(C,Y),X))&&eq(mul(Y,C),mul(mul(Z,C),Y))&&eq(mul(X,C),mul(C,X)));relations+=7;
  let pts=[id,X,Y,C,Z,[p-1,p-1,p-1,m-1],[0,0,0,m-1]];for(let i=0;i<50;i++)pts.push([mod(i*i+2*i,p),mod(i*7+1,p),mod(i*13+i*i,p),mod(i*i*13+17,m)]);
  for(let i=0;i<pts.length;i++)for(let j=0;j<pts.length;j++){let g=pts[i],h=pts[j],v=pts[(i*11+j*13)%pts.length];assert(eq(mul(mul(g,h),v),mul(g,mul(h,v))));assoc++}
  for(let r=1;r<p;r++){
   const act=g=>[mod(r*g[0],p),mod(r*g[1],p),mod(choose2(r)*g[0]+r*r*g[2],p),g[3]];
   for(let i=0;i<pts.length;i++)for(let j=0;j<pts.length;j+=2){assert(eq(act(mul(pts[i],pts[j])),mul(act(pts[i]),act(pts[j]))));tame++}
   for(let t=1;t<p;t++)for(let g of pts){let A=v=>[mod(t*v[0],p),mod(t*v[1],p),mod(choose2(t)*v[0]+t*t*v[2],p),v[3]];let u=mod(r*t,p),B=v=>[mod(u*v[0],p),mod(u*v[1],p),mod(choose2(u)*v[0]+u*u*v[2],p),v[3]];assert(eq(act(A(g)),B(g)));character++}
  }
 }
}
console.log(JSON.stringify({groups,assoc,tame,relations,power,character}));
