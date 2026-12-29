// Exact finite ring first-digit membership test using representative linear pR coordinates.
const ok=(b,m)=>{if(!b)throw Error(m)},mod=(x,M)=>(x%M+M)%M;
let panels=0,kernels=0,ranks=0,targets=0,top=0,solves=0,rows=0,chains=0;
for(let [p,s] of [[3,2],[3,3],[3,4],[5,2],[5,3]]){
 let h=p**s,w=(p-1)*h,M=p*p,N=p*h+1,zeros=n=>Array(n).fill(0),Q=zeros(w+1);
 for(let j=0;j<p;j++){let l=j*h,b=1n;for(let i=0;i<=l;i++){Q[i]=mod(Q[i]+Number(b%BigInt(p**3)),p**3);if(i<l)b=b*BigInt(l-i)/BigInt(i+1)}}
 let H=Q.slice(0,w).map(x=>mod(-x/p,M)),q=Q.slice(0,w).map(x=>x%M);
 function reduce(A){let a=A.slice();for(let j=a.length-1;j>=w;j--)if(a[j])for(let i=0;i<w;i++)a[j-w+i]=mod(a[j-w+i]-a[j]*q[i],M);a.length=w;for(let i=0;i<w;i++){a[i]=mod(a[i]||0,M);if(i>h)a[i]%=p}return a}
 function mul(a,b){let out=zeros(a.length+b.length-1),aa=a.flatMap((x,i)=>x?[[i,x]]:[]),bb=b.flatMap((x,i)=>x?[[i,x]]:[]);for(let [i,x]of aa)for(let [j,y]of bb)out[i+j]=mod(out[i+j]+x*y,M);return reduce(out)}
 function pow(a,k){let x=[1];while(k){if(k%2)x=mul(x,a);k=Math.floor(k/2);if(k)a=mul(a,a)}return x}
 function diffP(a,b){let v=zeros(h+1);for(let i=0;i<w;i++){let z=mod((a[i]||0)-(b[i]||0),M);ok(z%p===0,"p-divisible");if(i<=h)v[i]=z/p;else ok(z===0,"truncation")}return v}
 function inv(x){for(let y=1;y<p;y++)if(mod(x*y,p)===1)return y;throw Error("inv")}
 function div(a,b){let c=zeros(h+1);for(let i=0;i<=h;i++){let v=a[i]||0;for(let j=1;j<=i;j++)v-= (b[j]||0)*c[i-j];c[i]=mod(v*inv(b[0]),p)}return c}
 function prod(a,b){let out=zeros(h+1);for(let i=0;i<=h;i++)for(let j=0;j+i<=h;j++)out[i+j]=mod(out[i+j]+(a[i]||0)*(b[j]||0),p);return out}
 // pR kernel from literal pth powers, one pivot per p-multiple grade below ph.
 let K=[];
 for(let t=w;t<p*h;t+=p){let u=zeros(t/p+1);u[0]=1;u[t/p]=1;let z=diffP(pow(u,p),[1]),i=z.findIndex(x=>x!==0);ok(i===t-w,"kernel pivot");K.push(z);kernels++}
 ok(K.length===h/p,"kernel rank");ranks++;
 function canon(v){v=v.slice();for(let z of K){let i=z.findIndex(x=>x!==0),f=mod(v[i]*inv(z[i]),p);for(let j=i;j<=h;j++)v[j]=mod(v[j]-f*z[j],p)}return v}
 let root=zeros(w);for(let i=0;i<w;i++)if(H[i]%p){ok(i%p===0,"H_Q Frobenius");root[i/p]=H[i]%p}
 let Hroot=pow(root,p),U=div(diffP(reduce(H),Hroot),Hroot),key=new Set;
 let d=s-2,step=p**d,grid=Array.from({length:h/step+1},(_,i)=>i*step),basis=[];
 function eliminate(v,x){v=v.slice();x=x.slice();for(let b of basis){let f=mod(v[b.i]*inv(b.v[b.i]),p);for(let i=0;i<v.length;i++)v[i]=mod(v[i]-f*b.v[i],p);for(let i=0;i<x.length;i++)x[i]=mod(x[i]-f*b.x[i],p)}return [v,x]}
 for(let k=0;k<grid.length;k++){let B=zeros(h+1);B[grid[k]]=p-1;let v=canon(div(B,H));v.push(k===0?1:0);let x=zeros(grid.length);x[k]=1;[v,x]=eliminate(v,x);let i=v.findIndex(x=>x!==0);if(i>=0){basis.push({i,v,x});basis.sort((a,b)=>a.i-b.i)}}
 ok(basis.length===p*p-p+2,"restricted rank with constant");ranks++;
 for(let b=0;b<p;b++){
  let y=U.map((x,i)=>mod((i===0?b:0)-x,p)),target=canon(y);key.add(target.join(","));targets++;
  for(let c=1;c<p;c++){let [res,x]=eliminate([...target,c],zeros(grid.length));ok(res.every(v=>v===0),"target span");x=x.map(v=>mod(-v,p));let low=zeros(h+1);for(let k=0;k<grid.length;k++)low[grid[k]]=x[k];let B=zeros(w);
   if(d===0)low.forEach((v,i)=>B[i]=v);
   else {let V=zeros(w+1);for(let i of grid){let j=(w-i)/p;V[p*j]=mod(V[p*j]+low[i],p);V[j]=mod(V[j]-low[i],p)}for(let i=0;i<w;i++)B[i]=V[w-i];for(let i=1;i<=w;i++)if(i%p){let z=0;for(let j=i;j<=w;j*=p)z+=V[j];ok(z%p===0,"chain cancellation");chains++}}
   ok(B[0]===c,"constant");top++;solves++;
   let L=div(B.map(x=>mod(-x,p)),H),Z=L.map((x,i)=>mod(x-y[i],p)),fac=[1];
   for(let k=0;k<K.length;k++){let z=K[k],i=z.findIndex(x=>x!==0),e=mod(Z[i]*inv(z[i]),p);for(let j=i;j<=h;j++)Z[j]=mod(Z[j]-e*z[j],p);if(e){let u=zeros(w/p+k+1);u[0]=1;u[w/p+k]=1;fac=mul(fac,pow(u,e*p))}}
   ok(Z.every(x=>x===0),"kernel literal");let Hp=reduce(H.map((x,i)=>mod(x-p*B[i],M))),rhs=mul(mul(Hroot,[1+p*b]),fac);ok(Hp.every((x,i)=>x===rhs[i]),"literal radical equality");rows++;
  }
 }
 ok(key.size===p,"targets distinct");panels++;
}
console.log("PASS",{panels,kernels,ranks,targets,top,solves,rows,chains});
