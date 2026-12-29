// Exact finite ring first-digit membership test using representative linear pR coordinates.
const ok=(b,m)=>{if(!b)throw Error(m)},mod=(x,M)=>(x%M+M)%M;
let panels=0,kernels=0,ranks=0,targets=0,top=0,solves=0,rows=0,windows=0,slopes=0,unique=0,signedRows=0,lucas=0;
for(let [p,s] of [[3,2],[3,3],[5,2],[7,2]]){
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
 let Hroot=pow(root,p),U=div(diffP(reduce(H),Hroot),Hroot),key=new Set;let et=zeros(h+1);et[h]=1;let E=canon(div(et,H));ok(E[h]!==0&&E.slice(0,h).every(x=>!x),'exceptional line');let keys2=new Set;
 for(let b=0;b<p;b++){
  let y=U.map((x,i)=>mod((i===0?b:0)-x,p));let reduced=canon(y);key.add(reduced.join(','));keys2.add(reduced.slice(0,h).join(','));targets++;
  // Solve ℓ(B)=y by B=-H*y, add a kernel vector to prescribe every constant residue.
  let base=prod(H,y).map(x=>mod(-x,p)),adjust=prod(H,K[0]).map(x=>mod(-x,p));ok(adjust[0]!==0,"adjust top");
  for(let c=1;c<p;c++){
   let f=mod((c-base[0])*inv(adjust[0]),p),B=base.map((x,i)=>mod(x+f*adjust[i],p));ok(B[0]===c,"fixed constant");top++;
   let L=div(B.map(x=>mod(-x,p)),H);ok(canon(L).join(",")===reduced.join(","),"affine solution");solves++;
   // Construct x satisfying H_P x^p=(1+p)^b exactly in R from H_Q root and kernel generator.
   let Hp=reduce(H.map((x,i)=>mod(x-p*(B[i]||0),M)));
   // H_P = root^p * (1+p*(b + f*K0)) modulo p², so x=root^-1 * u0^-f.
   // Avoid unit inverse by multiplying the equation by root^p.
   let u0=zeros(w/p+1);u0[0]=1;u0[w/p]=1;
   let lhs=Hp,rhs=mul(mul(Hroot,[1+p*b]),pow(u0,f*p));ok(lhs.every((x,i)=>x===rhs[i]),'literal radical equation');rows++;
   // Synthetic f=U*P exact mod p^3, with arbitrary known low unit window and unknown U_h.
   let W=zeros(h+1);W[0]=1+c%(p-1);W[1]=c;W[h]=b;let P=Q.slice();for(let i=0;i<B.length;i++)P[i]=mod(P[i]+p*p*B[i],p**3);
   let F=zeros(N);for(let i=0;i<W.length;i++)if(W[i])for(let j=0;j<P.length;j++)F[i+j]=mod(F[i+j]+W[i]*P[j],p**3);
   let fN=F[N-1],C=F.slice();for(let j=C.length-1;j>=w;j--)if(C[j])for(let i=0;i<w;i++)C[j-w+i]=mod(C[j-w+i]-C[j]*Q[i],p**3);C.length=w;let e=C.map(v=>{ok(v%(p*p)===0,'primitive precision');return v/(p*p)});
   for(let q=0;q<p;q++){let Ulo=F.slice(w,N-1).map(x=>x%p);ok(Ulo[0]===W[0],'unit lead');Ulo.push(q);let V=div(e,Ulo);let expect=B.slice();expect[h]=mod(B[h]-(q-fN)*B[0]*inv(W[0]),p);ok(V.every((x,i)=>x===expect[i]),'triangular window');windows++;
   let Z=canon(div(V.map(x=>mod(-x,p)),H));ok(Z.slice(0,h).every((x,i)=>x===reduced[i]),'same layer quotient');let predicted=mod(reduced[h]+(q-fN)*B[0]*inv(W[0])*E[h],p);ok(Z[h]===predicted,'missing slope');slopes++;ok(Z.join(',')===reduced.join(',')?q===fN:q!==fN,'unique fN');unique++}

  }
 }
 ok(key.size===p&&keys2.size===p,'distinct targets modulo exceptional');panels++;
}
// Actual signed CRT rows at fixed small control primes; no exceptional-prime search.
const weights=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
function pw(a,k,m){let y=1;while(k){if(k%2)y=y*a%m;k=Math.floor(k/2);a=a*a%m}return y}
for(let p of [3,7,11]){
 let s=2,N=p**(s+1),M=p*N,g=2;while(new Set(Array.from({length:p-1},(_,t)=>pw(g,t,p))).size!==p-1)g++;
 function row(m){let tau=pw(g,m/p,m),u=1+p,ui=pw(u,m-m/p-1,m),a=1,out=[];for(let j=0;j<m/p;j++){let x=a,c=0,t=1;for(let k=0;k<p-1;k++){c+=weights[m%5][x%5]*pw(t,p-2,p);x=x*tau%m;t=t*mod(tau,p)%p}out.push(mod(c,p));a=a*ui%m;signedRows++}return out}
 let fine=row(p*M),coarse=row(M),u=0,v=0;for(let a=0;a<N;a++){let sum=0;for(let j=0;j<p;j++){sum+=fine[a+j*N];u=mod(u+j*fine[a+j*N],p)}ok(mod(sum,p)===coarse[a],'actual signed sibling refinement')}
 let b=1n;for(let a=N;a<p*N;a++){ok(Number(b%BigInt(p))===Math.floor(a/N),'literal Lucas');v=mod(v+Number(b%BigInt(p))*fine[a],p);b=b*BigInt(a+1)/BigInt(a+1-N);lucas++}ok(u===v,'actual sibling moment');
}
console.log("PASS",{panels,kernels,ranks,targets,top,solves,rows,windows,slopes,unique,signedRows,lucas});
