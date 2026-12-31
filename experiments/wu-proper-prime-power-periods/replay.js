// Exact algebraic replay; no floating-point values or randomized search.
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function primeFactors(a){const fs=[];for(let p=2n;p*p<=a;p++)if(a%p===0n){fs.push(p);while(a%p===0n)a/=p;} if(a>1n)fs.push(a);return fs}
function powmod(n,m,k){ // x^k in Z/m[x]/(x^n - 1 - x - ... - x^(n-1))
  const M=BigInt(m), z=()=>Array(n).fill(0n), mul=(a,b)=>{
    const c=Array(2*n-1).fill(0n);
    for(let i=0;i<n;i++)if(a[i])for(let j=0;j<n;j++)if(b[j])c[i+j]=(c[i+j]+a[i]*b[j])%M;
    for(let j=2*n-2;j>=n;j--)if(c[j])for(let h=1;h<=n;h++)c[j-h]=(c[j-h]+c[j])%M;
    return c.slice(0,n);
  };
  let a=z(),b=z();a[0]=1n;b[1]=1n;
  while(k){if(k&1n)a=mul(a,b);k>>=1n;if(k)b=mul(b,b)}
  return a;
}
function one(a){return a[0]===1n&&a.slice(1).every(x=>x===0n)}
function assert(b,msg){if(!b)throw Error(msg)}
let counts={dyadic:0,modular_order:0,lift:0,proper_divisor:0,seed_cycles:0};
for(let n=2;n<=28;n++)for(let e=1;e<=6;e++){
 let m=2**e,T=BigInt(n+1)*2n**BigInt(e-1);
 assert(one(powmod(n,m,T)),"dyadic period");
 for(const ell of primeFactors(T)){assert(!one(powmod(n,m,T/ell)),"dyadic least");counts.proper_divisor++}
 counts.dyadic++;
 if(n<=12&&e<=5){
  let a=Array(n).fill(0);a[n-1]=1;let b=a.slice(),steps=0;
  do{let s=b.reduce((u,v)=>u+v,0)%m;b=[...b.slice(1),s];steps++}while(!b.every((v,i)=>v===a[i]));
  assert(BigInt(steps)===T,"actual seed");counts.seed_cycles++;
 }
}
for(const [p,k] of [[2,1],[2,2],[2,3],[2,4],[2,5],[2,6],[3,1],[3,2],[3,3],[3,4],[5,1],[5,2],[7,1],[7,2]]){
 const q=p**k,Q=BigInt(q),P=BigInt(p),N=(Q**P-1n)/(Q-1n);
 assert(one(powmod(q,p,N)), "prime-mod candidate");
 for(const ell of primeFactors(N)){assert(!one(powmod(q,p,N/ell)),"prime-mod least");counts.proper_divisor++}
 counts.modular_order++;
 for(let e=2;e<=Math.max(3,k);e++){
  const T=N*P**BigInt(e-1);
  assert(one(powmod(q,p**e,T)),"lift period");
  assert(!one(powmod(q,p**e,T/P)),"exact lift");counts.lift++;
 }
}
console.log(JSON.stringify(counts));