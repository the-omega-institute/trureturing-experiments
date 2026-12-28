// Independent exact common-denominator audit for the high-contact construction.
let counts={profiles:0,rows:0,pairMoments:0,diagonals:0,capChecks:0,propagationStarts:0,dualityChecks:0};
const ck=(x)=>{if(!x)throw Error("exact failure")}, gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b),q=(a,b=1n)=>{let g=gcd(a,b);return [a/g,b/g]},add=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
for(let N=3;N<=28;N++){
 const n=BigInt(N),R=100n*n*n,Z=100n*n*R**(n-1n),A=Z-1n,branches=Array.from({length:N},(_,i)=>R**BigInt(i));
 let L=0n,M=0n,C=Array(N).fill(0n);
 for(let rev=0;rev<2;rev++){
  let used=Array.from({length:N},()=>q(0n));
  for(let i=0;i<N;i++){const ni=branches[i];L+=ni*A;M+=ni*A*A;C[rev?N-1-i:i]+=ni*A;for(let j=i+1;j<N;j++){
   let nj=branches[j],u=q(1n,4n*n*ni),v=q(4n*n*ni*Z*Z,nj*nj*A*A);
   ck(lt(v,q(1n,4n*n*nj)));ck(u[0]*v[0]*nj*nj*A*A===u[1]*v[1]*Z*Z);used[i]=add(used[i],u);used[j]=add(used[j],v);
   L+=2n*ni*Z;M+=ni*(A*A+Z*Z);C[rev?N-1-j:j]+=ni*(Z*Z-A*A);
   ck(ni*Z*Z<nj*A*A);counts.pairMoments++;
  }}
  for(let i=0;i<N;i++){ck(lt(used[i],q(1n,4n*branches[i])));counts.diagonals++;}counts.rows++;
 }
 for(let c of C){ck(c>0n && 50n*c<3n*A*Z);counts.capChecks++}
 ck(L*Z===M+C.reduce((x,y)=>x+y,0n));counts.dualityChecks++;
 for(let start=0;start<N;start++){let active=new Set([start]);let old=-1;while(old!==active.size){old=active.size;for(let j of [...active])for(let i=0;i<N;i++)if(i!==j){active.add(i);}}ck(active.size===N);counts.propagationStarts++}
 counts.profiles++;
}
console.log(counts);
