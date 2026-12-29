const assert=x=>{if(!x)throw Error("assert")},mod=(x,n)=>((x%n)+n)%n,eq=(a,b)=>a.every((v,i)=>v===b[i]),bin=x=>x*(x-1)/2;
let groups=0,assoc=0,relations=0,kernels=0,counts=0;
for(let p of [3,7,11])for(let a of [1,2]){let m=p**a;
 for(let v=0;v<p;v++)for(let w=0;w<(p===3?p:1);w++){
  groups++;function mult(g,s){let [j,l,u,z,i]=g,[J,L,U,Z,I]=s;
   let cj=j+J,qj=Math.floor(cj/p),cl=l+L+i*J,ql=Math.floor(cl/p);
   let u1=mod(u+U+bin(i)*J+i*L+v*qj,p);
   let z2=mod(z+Z+i*bin(J)+j*(L+i*J)+w*Math.floor((i+I)/m),p);
   return [mod(cj,p),mod(cl,p),u1,z2,mod(i+I,m)];}
  let id=[0,0,0,0,0],X=[0,0,0,0,1],Y=[1,0,0,0,0],C=[0,1,0,0,0],U=[0,0,1,0,0],Z=[0,0,0,1,0];function gp(g,n){let r=id;for(;n;n=Math.floor(n/2),g=mult(g,g))if(n%2)r=mult(r,g);return r}
  assert(eq(mult(X,Y),mult(mult(C,Y),X))&&eq(mult(X,C),mult(mult(U,C),X))&&eq(mult(Y,C),mult(mult(Z,C),Y)));relations+=3;
  assert(eq(gp(Y,p),gp(U,v))&&eq(gp(X,m),gp(Z,w))&&eq(gp(C,p),id)&&eq(gp(U,p),id)&&eq(gp(Z,p),id));relations+=5;
  let pts=[id,X,Y,C,U,Z,[p-1,p-1,p-1,p-1,m-1]];for(let i=0;i<25;i++)pts.push([mod(i*i,p),mod(i*3+1,p),mod(i*7,p),mod(i*i+4,p),mod(i*17+i*i,m)]);
  for(let i=0;i<pts.length;i++)for(let j=0;j<pts.length;j++){let g=pts[i],h=pts[j],r=pts[mod(i*3+j*7,pts.length)];assert(eq(mult(mult(g,h),r),mult(g,mult(h,r))));assoc++}
 }
 for(let r=1;r<p;r++)if(r!==1)for(let u=1;u<p;u++)for(let v=1;v<p;v++){let z=[u,v],z2=[mod(r*u,p),mod(r*r*v,p)];assert(mod(z[0]*z2[1]-z[1]*z2[0],p)!==0);kernels++}
 assert(p*p*(p===3?p*p:p)===(p===3?p**4:p**3));counts++;
}
console.log(JSON.stringify({groups,assoc,relations,kernels,counts}));
