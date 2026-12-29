// Exact conditional polynomial census controls. No actual golden-field occurrence assumed.
const ok=(x,m)=>{if(!x)throw Error(m)},mod=(x,M)=>(x%M+M)%M;
let seed=719;function rnd(n){seed=(1664525*seed+1013904223)>>>0;return seed%n}
let coeff=0,term=0,chainChecks=0,rows=0,tail=0,good=0,bad=0,compressed=0;
for(let [p,s,r,d] of [[3,5,1,4],[3,6,1,5],[3,6,2,4]]) {
 const h=p**s,w=(p-1)*h,M=p**d,zeros=n=>Array(n+1).fill(0);
 const inv=x=>{for(let y=1;y<M;y++)if(mod(x*y,M)===1)return y;throw Error("inverse")};
 const sparse=a=>a.flatMap((x,i)=>x?[[i,x]]:[]);
 const conv=(a,b)=>{let c=zeros(a.length+b.length-2),aa=sparse(a),bb=sparse(b);for(let [i,x] of aa)for(let [j,y] of bb)c[i+j]=mod(c[i+j]+x*y,M);return c};
 const add=(a,b,q=1)=>{for(let i=0;i<b.length;i++)a[i]=mod((a[i]||0)+q*b[i],M);return a};
 const choose=(n,k)=>{let c=1;for(let i=1;i<=k;i++)c=c*(n-i+1)/i;return c};
 let A=zeros(w);
 for(let k=0;k<p;k++){let N=h*k,off=w-N,c=1n;for(let j=0;j<=N;j++){A[off+j]=mod(A[off+j]+Number(c%BigInt(M)),M);if(j<N)c=c*BigInt(N-j)/BigInt(j+1)}}
 A[0]--;
 for(let j=0;j<=w;j++)for(let b=1;b<d;b++){if(Math.floor(A[j]/p**b)%p)ok(j%p**(s-b)===0,"A digit support");coeff++}
 let Ap=[[1]];for(let k=1;k<d;k++)Ap.push(conv(Ap[k-1],A));
 function H(V,e=d){
  let X=[1],out=[0];
  for(let k=1;k<=e;k++){
   X=conv(X,V);let v=0,u=k;while(u%p===0){u/=p;v++}
   let ec=(r+1)*(k-1)-v;if(ec>=e)continue;
   let C=(-1)**(k-1)*p**ec*inv(u);
   for(let l=0;l<e-ec;l++){out=add(out,conv(X,Ap[l]),mod(C*(-1)**l*choose(k+l-1,l),M));term++}
  }
  return out.map(x=>mod(x,p**e))
 }
 function chain(H,i,e){let v=0;for(let j=i;j<H.length;j*=p)v+=H[j];return mod(v,p**e)}
 function row(H,i,e){let v=0;for(let j=i;j<H.length;j+=i)v+=H[j];return mod(v,p**e)}
 function full(H,e){let yes=true;for(let i=1;i<p*h;i++)if(i%p){if(row(H,i,e))yes=false;rows++}return yes}
 function build(depth,breakAt=-1){
  let V=zeros(w),digits=[];
  for(let j=0;j<depth;j++){
   // Until the designated breaking digit use one stronger support level.
   let a=depth-1-j+(breakAt>=0&&j<breakAt?1:0),q=p**a,cut=w/q,Mj=p**(j+1),X=H(V,j+1);
   let D=zeros(w);
   // choose sparse free coordinates (multiples of p*q), and force leading unit at the first digit.
   for(let k=0;k<7;k++){let u=1+rnd(w/(p*q));D[p*q*u]=rnd(p)}
   if(j===0)D[w]=1;
   if(j===breakAt){for(let u=p*p*q;u<=w;u*=p)D[u]=0;D[p*q]=mod(-chain(X,1,j+1)/p**j-1,p)}
   for(let i=1;i<=cut;i++)if(i%p){let z=chain(X,i,j+1);ok(z%p**j===0,"prefix chain");let a1=0;for(let u=p*q*i;u<=w;u*=p)a1+=D[u];D[q*i]=mod(-z/p**j-a1,p);chainChecks++}
   if(j===breakAt)ok(D[q]!==0,"forced support violation");
   digits.push(D);add(V,D,p**j);
   let Y=H(V,j+1);for(let i=1;i<Y.length;i++)if(i%p){ok(chain(Y,i,j+1)===0,"exact chain cancellation");chainChecks++}
   ok(full(Y,j+1),"actual row cancellation");
  }
  return {V,digits}
 }
 // target depth d good, old-prefix depth d−1 observed at precision d both good and bad.
 let a=build(d);ok(full(H(a.V),d),"target");good++;
 let old=zeros(w);for(let j=0;j<d-1;j++)add(old,a.digits[j],p**j);
 let HH=H(old);for(let i=w+1;i<p*h;i++)if(i%p){ok(row(HH,i,d)===0,"good prefix high");tail++}
 for(let b=0;b<d-1;b++){
  let x=build(d-1,b),Y=H(x.V);let seen=false;
  for(let j=0;j<d-1;j++){let a=d-2-j,q=p**a,cap=0;for(let u=a+1;u<=d-1;u++)cap+=w/p**u;for(let i=1;i<=w/q;i++)if(i%p){let z=x.digits[j][q*i];if(i>cap)ok(z===0,'compressed support');if(j>0&&i>w/(p*q)){ok(z===(x.digits[j-1][p*q*(i-w/(p*q))]||0),'compressed tail');}compressed++}}
  for(let i=w+1;i<p*h;i++)if(i%p){let expected=mod(-(p**(d-1))*(x.digits[d-2][i-w]||0),M);ok(row(Y,i,d)===expected,"high identity");if(expected)seen=true;tail++}
  ok(seen,"old prefix nonliftable");bad++
 }
}
console.log("PASS",{coeff,term,chainChecks,rows,tail,good,bad,compressed});