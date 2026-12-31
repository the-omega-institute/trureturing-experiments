// Exact integer/rational controls for graph classification and tight-cycle radical path.
// Node, no dependencies.
const assert=(b,m)=>{if(!b)throw Error(m)};
let graphs=0;
for(let n=1;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const adj=(m,i,j)=>i!==j&&!!(m&(1<<E.findIndex(([a,b])=>(a===i&&b===j)||(a===j&&b===i))));
 const chordal=m=>{for(let S=0;S<1<<n;S++){const v=[];for(let i=0;i<n;i++)if(S>>i&1)v.push(i);if(v.length<4)continue;if(v.every(i=>v.filter(j=>adj(m,i,j)).length===2))return false;}return true};
 let count=0;for(let m=0;m<1<<E.length;m++){graphs++;if(chordal(m)||E.some((_,k)=>!(m>>k&1)&&chordal(m|1<<k)))continue;count++;assert(n===5&&[0,1,2,3,4].every(i=>[0,1,2,3,4].filter(j=>adj(m,i,j)).length===2),"not C5");assert(E.some((_,k)=>!(m>>k&1)&&E.some((_,l)=>l!==k&&!(m>>l&1)&&chordal(m|1<<k|1<<l))),"no fill2");}assert(count===(n===5?12:0),"wrong exceptional count");
}
// For vectors (1, j sqrt(D)), d_j=1+D j² and g_ij=1+Dij.
// Path polar angles atan(j sqrtD) strictly increasing from 0 to <pi/2.
// Use integer factor g+i sqrtD (j-i), so the full cyclic product is real.
let factors=0, subsets=0, dots=0;
for(let D of [2n,3n,5n,6n,7n,10n])for(let n=3;n<=9;n++){
 const add=(x,y)=>[x[0]+y[0],x[1]+y[1]];
 const mul=(x,y)=>[x[0]*y[0]-D*x[1]*y[1],x[0]*y[1]+x[1]*y[0]];
 const eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
 const d=i=>1n+D*BigInt(i*i),dot=(i,j)=>1n+D*BigInt(i*j);
 const edge=(i,j)=>[dot(i,j),BigInt(j-i)];
 const E=Array.from({length:n},(_,i)=>edge(i,(i+1)%n));
 const all=E.reduce(mul,[1n,0n]),norm=Array.from({length:n},(_,i)=>d(i)).reduce((a,b)=>a*b,1n);
 assert(eq(all,[norm,0n]),"closed path product");factors+=n;
 for(let mask=0;mask<1<<n;mask++){
  const flipped=E.map(([a,b],i)=>[a,(mask>>i&1)?-b:b]).reduce(mul,[1n,0n]);
  assert(eq(flipped,all)===(mask===0||mask===((1<<n)-1)),"radical proper flip");subsets++;
 }
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let prod=[1n,0n],den=1n;for(let k=i;k<j;k++){prod=mul(prod,edge(k,k+1));if(k>i)den*=d(k);}
  assert(prod[0]===den*dot(i,j),"Gram path rational real part");dots++;
 }
}
console.log("PASS graphs",graphs,"cycle edge factors",factors,"flip subsets",subsets,"full Gram dots",dots);
