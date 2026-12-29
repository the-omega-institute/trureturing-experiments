// Benign arithmetic exact coefficient census audit. No field-lift occurrence assumption.
let seed=123;function rand(n){seed=(1664525*seed+1013904223)>>>0;return seed%n}
const assert=(x,m)=>{if(!x)throw Error(m)},mod=(x,p)=>(x%p+p)%p;
function Qstar(p,h){let l=(p-1)*h,M=p*p,A=Array(l+1).fill(0);
 for(let j=0;j<p;j++){let n=h*j,off=l-n,c=1n;for(let k=0;k<=n;k++){A[off+k]=(A[off+k]+Number(c%BigInt(M)))%M;c=c*BigInt(n-k)/BigInt(k+1)}}return A
}
function Hvec(A,B,p){let M=p*p,H=Array(2*(B.length-1)+1).fill(0);for(let j=1;j<B.length;j++){H[j]=mod(H[j]+B[j],M);if(B[j])for(let i=1;i<A.length;i++)if(A[i])H[i+j]=mod(H[i+j]-A[i]*B[j],M)}return H}
function row(H,i,p){let a=0;for(let j=i;j<H.length;j+=i)a+=H[j];return mod(a,p*p)}
function Dlift(D,p,l){let B=Array(l+1).fill(0);for(let j=1;j<D.length;j++){B[j]=mod(B[j]-D[j],p);B[p*j]=mod(B[p*j]+D[j],p)}return B}
let panels=0,qCoeff=0,basis=0,lifts=0,highChecks=0,successful=0,distinct=0;
for(let [p,s] of [[3,3],[3,4],[5,3],[7,3]]){
 let h=p**s,l=(p-1)*h,m=l/p,A=Qstar(p,h);assert(A[0]===1,'Qstar constant');A[0]=0;let L=Array(l+1).fill(0);
 for(let j=1;j<p;j++){let inv=1;while(j*inv%p!==1)inv++;let c=mod((j%2===1?1:-1)*inv,p);L[j*h]=mod(L[j*h]+c,p);L[j*h/p]=mod(L[j*h/p]-c,p)}
 for(let i=1;i<=l;i++){assert(A[i]%p===0&&A[i]/p===L[i],'Qstar first layer');qCoeff++}
 let low=Array.from({length:l},(_,i)=>i+1).filter(i=>i%p!==0),high=Array.from({length:h-1},(_,i)=>l+i+1).filter(i=>i%p!==0);
 // Every D basis vector, direct H convolution and high rows; includes zero top cases for linear map.
 for(let j=1;j<=m;j++){let D=Array(m+1).fill(0);D[j]=1;let H=Hvec(A,Dlift(D,p,l),p);for(let i of high){assert(row(H,i,p)===((i-l===j)?p:0),'high basis');highChecks++}basis++}
 // Random first-layer residues with top unit; high obstructions checked independently.
 let seen=new Set;
 for(let t=0;t<30;t++){
  let D=Array(m+1).fill(0);for(let j=1;j<=m;j++)if(t%2===1||j%p===0)D[j]=rand(p);D[m]=1+rand(p-1);
  let B=Dlift(D,p,l);let initial=Hvec(A,B,p);assert(low.every(i=>row(initial,i,p)%p===0),'first layer');
  let ok=D.every((x,j)=>j%p===0||x===0);assert(high.every(i=>row(initial,i,p)===0)===ok,'lift iff');
  for(let rep=0;rep<3;rep++){
   let V=Array(l+1).fill(0);for(let j=p;j<=l;j+=p)V[j]=rand(p);
   if(ok){ // Arbitrary p-divisible next digits; descending p-free pivots.
    for(let i of low.slice().reverse()){let a=row(initial,i,p)/p;for(let j=i;j<=l;j+=i)a+=V[j];V[i]=mod(-a,p)}
   }else for(let i of low)V[i]=rand(p);
   let C=B.map((b,j)=>b+p*V[j]),H=Hvec(A,C,p);
   let all=[...low,...high].every(i=>row(H,i,p)===0);assert(all===ok,'second layer');
   if(ok){successful++;let key=C.join(',');if(!seen.has(key))distinct++;seen.add(key)}
   lifts++;
  }
 }
 panels++;
}
console.log(JSON.stringify({panels,qCoeff,basis,lifts,highChecks,successful,distinct}));