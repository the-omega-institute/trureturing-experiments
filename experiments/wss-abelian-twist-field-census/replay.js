// Exact abstract Eisenstein coefficient/embedded finite abelian group controls.
const ok=(b,m)=>{if(!b)throw Error(m)},mod=(x,M)=>(x%M+M)%M;
let builds=0,rows=0,top=0,chains=0,groups=0,pairs=0,comps=0,counts=0;
for(let [p,s,r] of [[3,2,1],[3,3,1],[5,2,1],[3,1,1]]){
 const k=s-r,h=p**s,w=(p-1)*h,M=p**(k+1),zeros=n=>Array(n+1).fill(0);
 const inv=x=>{for(let y=1;y<M;y++)if(mod(x*y,M)===1)return y;throw Error("inverse")};
 const sparse=a=>a.flatMap((x,i)=>x?[[i,x]]:[]);
 const conv=(a,b)=>{let c=zeros(a.length+b.length-2);for(let [i,x]of sparse(a))for(let [j,y]of sparse(b))c[i+j]=mod(c[i+j]+x*y,M);return c};
 const add=(a,b,q=1)=>{for(let i=0;i<b.length;i++)a[i]=mod((a[i]||0)+q*b[i],M);return a};
 let A=zeros(w);
 for(let t=0;t<p;t++){let N=h*t,off=w-N,c=1n;for(let j=0;j<=N;j++){A[off+j]=mod(A[off+j]+Number(c%BigInt(M)),M);if(j<N)c=c*BigInt(N-j)/BigInt(j+1)}}
 A[0]--;
 let Ap=[[1]];for(let t=1;t<k;t++)Ap.push(conv(Ap[t-1],A));
 function H(V,e){let out=[0],X=[1];for(let j=1;j<=e;j++){X=conv(X,V);let v=0,u=j;while(u%p===0){u/=p;v++}let ec=(r+1)*(j-1)-v;if(ec>=e)continue;let c=(-1)**(j-1)*p**ec*inv(u),bc=1;for(let l=0;l<e-ec;l++){out=add(out,conv(X,Ap[l]),mod(c*(-1)**l*bc,M));bc=bc*(j+l)/(l+1)}}return out.map(x=>mod(x,p**e))}
 function chain(H,i,e){let z=0;for(let j=i;j<H.length;j*=p)z+=H[j];return mod(z,p**e)}
 function full(H,e){let yes=true;for(let i=1;i<p*h;i++)if(i%p){let z=0;for(let j=i;j<H.length;j+=i)z+=H[j];if(mod(z,p**e))yes=false;rows++}return yes}
 for(let d=0;d<=k;d++){
  let W=M,C=BigInt(p)**BigInt((k+1)*(w-1)),S=0;for(let j=1;j<=d;j++)S+=w/p**j;
  let P=BigInt(p)**BigInt(d*w-S),exact=C/P;if(d<k)exact-=C/(P*BigInt(p)**BigInt(w-w/p**(d+1)));ok(exact>0n,"positive fixed constant");counts++;
  for(let b0=1;b0<W;b0++)if(b0%p){
   let V=zeros(w);for(let j=0;j<d;j++){
    let a=d-1-j,q=p**a,X=H(V,j+1),D=zeros(w),t=Math.floor(b0/p**j)%p;D[w]=t;
    for(let i=1;i<=w/q;i++)if(i%p){let z=chain(X,i,j+1),free=0;ok(z%p**j===0,"previous threshold");for(let u=p*q*i;u<=w;u*=p)free+=D[u];D[q*i]=mod(-z/p**j-free,p);chains++}
    ok(D[w]===t,"top fixed");top++;
    // Explicit chain-kernel top adjust changes top by one and each chain by zero.
    let K=zeros(w);K[w]=1;K[w/p]=p-1;for(let i=1;i<=w/q;i++)if(i%p){ok(chain(K,i,1)===0,"top adjustment kernel");chains++}
    add(V,D,p**j);ok(full(H(V,j+1),j+1),"all rows at target prefix");
   }
   // Extra digit sets the prescribed twist, preserving all previous readouts.
   V[w]=b0;
   if(d<k){if(full(H(V,d+1),d+1))V[1]=mod(V[1]+p**d,M);ok(!full(H(V,d+1),d+1),"exact failure next depth")}
   if(d>0)ok(full(H(V,d),d),"exact lower threshold");
   ok(V[w]===b0,"fixed twist after failure adjustment");top++;builds++;
  }
 }
 // Enumerate actual diagonal fixed subgroups inside common C_(s+1) U_(p^(s+1-r)).
 const cm=p**(s+1),um=p**(s+1-r),phi=a=>(p-1)*p**(a-1),units=Array.from({length:cm-1},(_,i)=>i+1).filter(x=>x%p);
 const pow=(x,n,m)=>{let a=1;while(n-- >0)a=a*x%m;return a};
 let F=[];
 for(let a=r;a<=s+1;a++){let ma=p**a;for(let z=0;z<p**(a-r);z++)if(a===r||z%p){let tw=1+p**r*z,S=new Set;for(let t=0;t<um;t++)for(let x of units)if(x*pow(tw,t,ma)%ma===1)S.add(t*cm+x);ok(units.length*um/S.size===phi(a),"fixed degree");F.push({a,tw,S});groups++}}
 for(let X of F)for(let Y of F)if(X.a<=Y.a){let c=r;while(c<X.a&&mod(X.tw-Y.tw,p**(c+1))===0)c++;let I=0,J=0;for(let t of Y.S)if(X.S.has(t)){I++;if(t<cm)J++}
  let G=units.length*um,degree=G/I,e=units.length/J,inter=G/(X.S.size*Y.S.size/I);
  ok(inter===phi(c),"embedded intersection");ok(degree===phi(Y.a)*p**(X.a-c)&&e===phi(Y.a)&&degree/e===p**(X.a-c),"compositum e/f");ok((I===Y.S.size)===(c===X.a),"inclusion");pairs++;comps++
 }
}
console.log("PASS",{builds,rows,top,chains,groups,pairs,comps,counts});