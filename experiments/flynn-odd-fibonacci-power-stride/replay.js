// Direct exact Fibonacci cycle block sums, not Binet or geometric expansion.
const mod=(a,m)=>(a%m+m)%m;
function assert(b,s){if(!b)throw Error(s);}
function choose(n,k){let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-k+i)/BigInt(i);return z}
let count=0,nonres=0,res=0,passes=0,bound=0,terms=0;
for(const p of [17,23,47]){
 const T=4*p, exact=[0n,1n];
 for(let i=2;i<=T+1;i++)exact[i]=exact[i-1]+exact[i-2];
 const N=exact[2*p];assert(N%2n===1n&&N%5n!==0n&&(N+1n)%BigInt(T)===0n,'family');
 const blocks=(N+1n)/BigInt(T), f=[0n,1n];
 for(let i=2;i<=T+1;i++)f[i]=(f[i-1]+f[i-2])%N;
 assert(f[T]===0n&&f[T+1]===1n,'period');
 for(let k=1;k<p;k++){
  const fk=f.slice(0,T).map(x=>x**BigInt(k)%N);
  for(let d=1;d*k<p;d++){
   const reson=k%2===0&&((k/2)*d)%2===0,h=k/2;
   const a=reson?5n**BigInt(h):1n,b=reson?choose(k,h):0n;
   for(let r=0;r<T;r++){
    let cycle=0n;
    for(let i=0;i<T;i++)cycle=(cycle+fk[(r+d*i)%T])%N,terms++;
    const S=mod(blocks*cycle-fk[r],N);
    const signed=reson&&((h*(r+1))%2!==0)?-b:b;
    assert(mod(a*S+a*fk[r]-signed,N)===0n,'direct residue');
    if(!reson){nonres++;assert((S===0n)===(r%(2*p)===0),'full r iff')}
    else {res++;assert((S===0n)===(mod(a*fk[r]-signed,N)===0n),'resonance');
      if(N>a*exact[r]**BigInt(k)+b){bound++;assert(S!==0n,'large family exclusion')}}
    if(S===0n)passes++;
    count++;
   }
  }
 }
}
console.log({count,nonres,res,passes,bound,terms});
