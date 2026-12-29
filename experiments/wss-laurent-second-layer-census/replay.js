// Exact formal coefficient controls, no actual golden polynomial sampling.
const ok=x=>{if(!x)throw Error("assert")};let qchecks=0,bchecks=0,lifts=0,hiChecks=0;
for(let [p,s] of [[3,3],[3,4],[5,3],[7,3]]){
 let h=p**s,d=(p-1)*h,m=d/p,M=p*p,mod=x=>((x%M)+M)%M,inv=x=>{for(let y=1;y<M;y++)if(x*y%M===1)return y;throw Error("inverse")};
 // Literal Q*(X)=sum_{j=0}^{p-1} X^{(p-1-j)h}(1+X)^{jh}.
 let Q=Array(d+1).fill(0);for(let j=0;j<p;j++){let N=j*h,c=1n,shift=(p-1-j)*h;for(let k=0;k<=N;k++){Q[shift+k]=mod(Q[shift+k]+Number(c%BigInt(M)));if(k<N)c=c*BigInt(N-k)/BigInt(k+1)}}
 let A=Q.slice();A[0]=mod(A[0]-1);let L=Array(d+1).fill(0);for(let j=1;j<p;j++){let c=((j%2)?1:-1)*inv(j);L[j*h]=mod(L[j*h]+p*c);L[j*h/p]=mod(L[j*h/p]-p*c)}for(let i=0;i<=d;i++){ok(A[i]===L[i]);qchecks++}
 let indices=Array.from({length:p*h-1},(_,i)=>i+1).filter(i=>i%p!==0),nz=A.map((v,i)=>[i,v]).filter(([i,v])=>v!==0);
 for(let j=1;j<=m;j++){
  let B=Array(d+1).fill(0);B[d]=1;B[m]=mod(B[m]-1);B[p*j]=mod(B[p*j]+1);B[j]=mod(B[j]-1);if(B[d]%p===0)continue; // actual unit slot
  let H=Array(2*d+1).fill(0);for(let i=1;i<=d;i++)if(B[i]){H[i]=mod(H[i]+B[i]);for(let [k,v] of nz)H[i+k]=mod(H[i+k]-v*B[i])}
  let read=(V,i,modulus)=>{let z=0;for(let n=i;n<V.length;n+=i)z+=V[n];return ((z%modulus)+modulus)%modulus};
  let D=i=>Number(i===j)+Number(i===m);
  for(let i of indices){ok(read(H,i,p)===0);bchecks++;if(i>d){ok(read(H,i,M)===p*(D(i-d)%p));hiChecks++}}
  let high=indices.filter(i=>i>d).every(i=>read(H,i,M)===0);ok(high===(j%p===0));
  if(high){let V=Array(d+1).fill(0);for(let i of indices.filter(i=>i<=d).reverse()){let r=read(H,i,M)/p;let z=0;for(let n=2*i;n<=d;n+=i)z+=V[n];V[i]=(((-r-z)%p)+p)%p;}let N=H.map((x,i)=>mod(x+p*(V[i]||0)));ok(indices.every(i=>read(N,i,M)===0));lifts++}
 }
}
text({qchecks,bchecks,hiChecks,lifts})