// Independent exact finite certificate; all arithmetic integers BigInt.
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
let intervals=0,tuples=0,checked=0,ans=[],maxs=[];
const expected=[816,840,999,1050,1080,1120,1120,1200,1333,1408,1485,1564,1645,1656,1813,1900,1974,2080,2173,2184]; let cache=new Map();
for(let b=36n;b<=55n;b++){
 let F=[];for(let q=1n;q<=b;q++)for(let a=0n;a<=q;a++)if(gcd(a,q)==1n)F.push([a,q]);
 F.sort(([a,q],[c,e])=>Number(a*e-c*q));
 let C=(b-1n)*(b-2n),accepted=[];
 for(let m=1n;m<=C;m++){let pass=true;for(let i=1;i<F.length;i++){intervals++;let [a,q]=F[i-1],[c,e]=F[i];if((m*a+q-1n)/q>m*c/e){pass=false;break}}if(pass)accepted.push(m)}
 let M=accepted[0], Wmax=0n;
 if(M!==BigInt(expected[Number(b-36n)]))throw Error("first scale");
 for(let j=2;2n**BigInt(j)<=b;j++){
  let E=new Set();
  function row(k,lo,prod,l){if(k===j){for(let f=1n;f*prod<=b;f++){let x=f*l;for(let d=1n;d<=x;d++)if(x%d===0n)E.add(d)}return}
   for(let c=lo;prod*c<=b;c++)row(k+1,c,prod*c,lcm(l,c))}
  row(0,2n,1n,1n);let es=[...E].sort((a,b)=>Number(a-b)),mx=0n;
  function visit(ds,start){if(ds.length===j+1){tuples++;if(ds[0]===1n)return;for(let i=0;i<ds.length;i++)for(let k=0;k<i;k++)if(gcd(ds[i],ds[k])===1n)return;
   checked++;let h=ds.reduce(gcd),D=[...new Set(ds.map(d=>d/h))],W=D[D.length-1],C=(W-1n)*(W-2n);if(W===1n)C=0n;
   let key=D.join(),H=cache.get(key);if(H===undefined){let ok=Array(Number(C)+1).fill(false);ok[0]=true;H=0n;for(let x=1n;x<=C;x++){ok[Number(x)]=D.some(d=>d<=x&&ok[Number(x-d)]);if(!ok[Number(x)])H=x+1n}cache.set(key,H)}
   let sum=ds.reduce((s,d)=>s+d,0n),B=h===1n?H:h===2n?sum/2n+2n*H-1n:sum+h*(H-1n);
   if(B>M)throw Error("simplex bound");if(B>mx)mx=B;return}
   for(let i=start;i<es.length;i++)visit([...ds,es[i]],i)}
  visit([],0);if(mx>Wmax)Wmax=mx;
 }ans.push(Number(M));maxs.push(Number(Wmax));
}
if(tuples!==373540)throw Error("coverage");
console.log("PASS",intervals,tuples,checked,ans,maxs);
