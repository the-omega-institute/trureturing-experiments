const ck=(x,m)=>{if(!x)throw Error(m||"assert")},gcd=(a,b)=>b?gcd(b,a%b):a;
let rows=[],pairs=0,steps=0;
for(let n of [4,8,49,6,12,18,14,28,21]){let best=0,reduced=0,count=0;for(let a=0;a<n;a++)for(let b=0;b<n;b++){if(gcd(gcd(a,b),n)!==1)continue;count++;let x=a,y=b,seen=new Set;do{seen.add(x);[x,y]=[y,(x+y)%n];steps++}while(x!==a||y!==b);if(!seen.has(0)){best=Math.max(best,seen.size);if(seen.size===n-1)reduced++}}
ck(reduced===0,"reduced composite");pairs+=count;rows.push([n,count,best,reduced])}
// Direct Q-base offdiagonal and scalar mod 5.
const Q=[[0n,1n],[1n,1n]],I=[[1n,0n],[0n,1n]],mm=(A,B)=>A.map(r=>[0,1].map(j=>r[0]*B[0][j]+r[1]*B[1][j]));let liftChecks=0;
for(let [p,t] of [[3n,8],[5n,20]]){let A=I;for(let j=0;j<t;j++)A=mm(A,Q);ck(A[0][1]%p===0n&&A[0][1]%(p*p)!==0n);ck(A.every((r,i)=>r.every((x,j)=>(x-I[i][j])%p===0n)));for(let a=2n;a<=5n;a++){let m=p**a,T=t*Number(p**(a-2n)),B=I;for(let j=0;j<T;j++)B=mm(B,Q).map(r=>r.map(x=>x%m));ck(B[0][1]%(p**(a-1n))===0n&&B[0][1]%m!==0n);for(let j=0n;j<p;j++)for(let y=1n;y<p;y++){let x=j*p**(a-1n),s=new Set;for(let k=0n;k<p;k++){s.add((x/(p**(a-1n)))%p);[x,y]=[(B[0][0]*x+B[0][1]*y)%m,(B[1][0]*x+B[1][1]*y)%m]}ck(s.size===Number(p));liftChecks++}}}
console.log("PASS finite exceptions",JSON.stringify(rows),"primitive pairs",pairs,"orbit terms",steps,"last-digit lifts",liftChecks);
let primeRows=[],primePairs=0;for(let p of [2,3,5,7,11,13,17]){let reduced=0,wit=null;for(let a=0;a<p;a++)for(let b=0;b<p;b++){if(a===0&&b===0)continue;primePairs++;let x=a,y=b,S=new Set;do{S.add(x);[x,y]=[y,(x+y)%p]}while(x!==a||y!==b);if(!S.has(0)&&S.size===p-1){reduced++;wit=[a,b]}}ck((reduced>0)===[5,11,13,17].includes(p));primeRows.push([p,reduced,wit])}console.log("PASS small prime controls",JSON.stringify(primeRows),primePairs);
