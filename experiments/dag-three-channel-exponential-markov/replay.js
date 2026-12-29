const assert=(b,msg)=>{if(!b)throw Error(msg)};
let complete=0,closureChecks=0,rawTables=0,fullDegrees=0,extra=0;
const key=a=>a.join(',');
function make(N){
 const E=[];for(let i=0;i<N;i++)for(let a=0;a<2;a++)for(let b=0;b<2;b++){
   let c=N-1;
   if(a===b&&i<N-1)c=i;
   else if(a===0&&b===1&&i>0)c=i-1;
   E.push([2*i+a,2*i+b,c]);
 }return E
}
function marg(E,x,N){const r=Array(5*N).fill(0n);E.forEach(([a,b,c],i)=>{r[a]+=x[i];r[2*N+b]+=x[i];r[4*N+c]+=x[i]});return r}
function* vectors(N,i=0,t=[]){if(i===N){yield t;return}for(let j=0n;j<=2n**BigInt(i);j++)yield* vectors(N,i+1,[...t,j])}
for(let N=1;N<=40;N++){
 const E=make(N),p=[],q=[];
 for(let i=0;i<N;i++)for(let a=0;a<2;a++)for(let b=0;b<2;b++){p.push(a===b?2n**BigInt(i):0n);q.push(a===b?0n:2n**BigInt(i))}
 const target=marg(E,p,N);assert(key(target)===key(marg(E,q,N)),'margin');
 assert(p.reduce((a,b)=>a+b,0n)===2n*(2n**BigInt(N)-1n),'degree');fullDegrees++;
 const S=new Map;for(const e of E)for(let mask=0;mask<8;mask++){const s=e.map((v,i)=>mask>>i&1?v:-1);S.set(key(s),s)}
 assert(S.size===(N===1?18:21*N-1),'closure size');
 for(const x of S.values())for(const y of S.values()){
   assert(S.has(key(x.map((v,i)=>v===y[i]?v:-1))),'meet');closureChecks++;
 }
 // Independent exact rows; elimination via fraction-free integer row operations
 const M=Array.from({length:5*N},(_,j)=>E.map(([a,b,c])=>BigInt(j===a||j===2*N+b||j===4*N+c)));
 let rank=0;
 for(let c=0;c<4*N;c++){
   let j=M.findIndex((r,i)=>i>=rank&&r[c]!==0n);if(j<0)continue;
   [M[j],M[rank]]=[M[rank],M[j]];
   for(let i=rank+1;i<M.length;i++)if(M[i][c]!==0n){
     const a=M[rank][c],b=M[i][c];for(let k=c;k<4*N;k++)M[i][k]=a*M[i][k]-b*M[rank][k]
   }rank++;
 }
 assert(rank===4*N-1,'rank');
 if(N<=6){let count=0;
  for(const t of vectors(N)){
   const x=t.flatMap((a,i)=>[a,2n**BigInt(i)-a,2n**BigInt(i)-a,a]);rawTables++;
   if(key(marg(E,x,N))===key(target)){count++;assert(key(x)===key(p)||key(x)===key(q),'unexpected fiber')}
  }assert(count===2,'two points');complete++;
 }
 // Non-special random fibres: exact integer difference movement feasible.
 for(let seed=0;seed<20;seed++){
   const t=BigInt(seed%5-2),g=p.map((v,i)=>v-q[i]);
   const x=g.map((v,i)=>v<0n?-v*5n+BigInt((i+seed)%7):v*5n+BigInt((i+seed)%7));
   const y=x.map((v,i)=>v+t*g[i]);
   assert(y.every(v=>v>=0n)&&key(marg(E,x,N))===key(marg(E,y,N)),'arbitrary fiber');
   const step=t<0n?-1n:1n;
   for(let j=0n;j!==t;j+=step){assert(x.map((v,i)=>v+j*g[i]).every(v=>v>=0n),'intermediate');extra++}
 }
}
console.log(JSON.stringify({complete,closureChecks,rawTables,fullDegrees,extra,status:'PASS'}));
