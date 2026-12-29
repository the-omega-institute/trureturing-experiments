// Benign exact third-layer arithmetic check. Independent chain-coordinate solver.
const assert=(b,m)=>{if(!b)throw Error(m)},mod=(x,n)=>(x%n+n)%n;
let seed=123456;function rand(n){seed=(1664525*seed+1013904223)>>>0;return seed%n}
function Qstar(p,h){let l=(p-1)*h,M=p**3,A=Array(l+1).fill(0);for(let j=0;j<p;j++){
 let n=h*j,off=l-n,c=1n;for(let k=0;k<=n;k++){A[off+k]=mod(A[off+k]+Number(c%BigInt(M)),M);c=c*BigInt(n-k)/BigInt(k+1)}
}A[0]--;return A}
function sparse(A){return A.flatMap((x,i)=>x?[[i,x]]:[])}
function conv(A,B,M,n=A.length+B.length-1){let C=Array(n).fill(0),a=sparse(A),b=sparse(B);for(let [i,x]of a)for(let [j,y]of b)if(i+j<n)C[i+j]=mod(C[i+j]+x*y,M);return C}
function addTerm(H,A,c,M){for(let i=0;i<A.length;i++)H[i]=mod(H[i]+c*A[i],M)}
function chain(H,i,p){let s=0;for(let j=i;j<H.length;j*=p)s+=H[j];return mod(s,p)}
function row(H,i,M){let s=0;for(let j=i;j<H.length;j+=i)s+=H[j];return mod(s,M)}
function frob(F,p,w){let V=Array(w+1).fill(0);for(let j=1;j<F.length;j++){V[p*p*j]+=F[j];V[p*j]-=F[j]}return V}
let panels=0,recip=0,bases=0,forced=0,high=0,lowChecks=0,secondChoices=0,thirdChoices=0,nonlinear=0;
for(let [p,s,r] of [[3,4,1],[3,5,2],[5,4,1]]){
 let h=p**s,w=(p-1)*h,m=w/p,n=m/p,t=n/p,M=p**3,A=Qstar(p,h),L=A.map(x=>x/p%p);
 for(let j=1;j<=w;j++){assert(A[j]%p===0&&(j%p===0||A[j]===0),'reciprocal support');recip++}
 let low=Array.from({length:w},(_,j)=>j+1).filter(j=>j%p!==0),highRows=Array.from({length:h-1},(_,j)=>w+j+1).filter(j=>j%p!==0);
 // Audit high forced V1 chain equation on every F basis via sparse L convolution.
 for(let k=1;k<=n;k++){let F=Array(n+1).fill(0);F[k]=1;let V0=frob(F,p,w),C=conv(L,V0,p);for(let i of low)if(i>m){assert(chain(C,i,p)===mod(i===m+k?-1:0,p),'forced high basis');forced++}bases++}
 // Use a chain solver with p-divisible choices; no descending divisor-row triangular solution.
 for(let mode=0;mode<2;mode++)for(let rep=0;rep<4;rep++){
  let F=Array(n+1).fill(0);for(let j=1;j<=n;j++)if(mode===1||j%p===0)F[j]=rand(p);F[n]=1+rand(p-1);if(mode===1)F[1]=1;
  let V0=frob(F,p,w),C=conv(L,V0,p);let ok=F.every((x,j)=>j%p===0||x===0);assert(ok===(mode===0),'support');
  for(let z=0;z<2;z++){
   let V1=Array(w+1).fill(0);
   // A uniform random free assignment for the p²-divisible positions.
   for(let i=p*p;i<=w;i+=p*p)V1[i]=rand(p);
   for(let i of low){
    let target=chain(C,i,p),sum=0;for(let j=p*p*i;j<=w;j*=p)sum+=V1[j];
    if(i<=m){V1[p*i]=mod(target-sum,p);V1[i]=0}else V1[i]=target
    assert(chain(V1,i,p)===target,'second layer chain')
   }
   // All p-free V1 vanish iff F p-supported.
   assert(low.every(i=>V1[i]===0)===ok,'second digit condition');
   // Form third H through independent expansion of terms, sparse multiplications.
   let H=Array(3*w+1).fill(0);addTerm(H,V0,1,M);addTerm(H,V1,p,M);
   let AV0=conv(A,V0,M),AV1=conv(A,V1,M),A2V0=conv(A,AV0,M);
   addTerm(H,AV0,-1,M);addTerm(H,AV1,-p,M);addTerm(H,A2V0,1,M);
   if(r===1){let inv2=(M+1)/2;addTerm(H,conv(V0,V0,M),-p*p*inv2,M);nonlinear++}
   assert(low.every(i=>row(H,i,M)%(p*p)===0),'second conductor');
   for(let i of highRows){assert(row(H,i,M)===mod(-p*p*(V1[i-w]||0),M),'third high');high++}
   assert(highRows.every(i=>row(H,i,M)===0)===ok,'third lift criterion');secondChoices++;
   if(ok){ // Solve final row conditions using independent chain sums of the residual H/p².
    let rhs=Array(low.length).fill(0);
    // descending divisibility inversion, with high fundamental rows already zero.
    for(let k=low.length-1;k>=0;k--){let i=low[k],s=row(H,i,M)/(p*p);for(let j=k+1;j<low.length;j++)if(low[j]%i===0)s+=rhs[j];rhs[k]=mod(-s,p)}
    let V2=Array(w+1).fill(0);for(let j=p;j<=w;j+=p)V2[j]=rand(p);for(let k=0;k<low.length;k++){let i=low[k],s=0;for(let j=p*i;j<=w;j*=p)s+=V2[j];V2[i]=mod(rhs[k]-s,p)}
    addTerm(H,V2,p*p,M);
    for(let i of [...low,...highRows]){assert(row(H,i,M)===0,'third full row');lowChecks++}
    thirdChoices++
   }
  }
 }
 panels++;
}
console.log(JSON.stringify({panels,recip,bases,forced,high,lowChecks,secondChoices,thirdChoices,nonlinear}));