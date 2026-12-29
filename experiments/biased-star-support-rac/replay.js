// Exact controls for the star-support biased random-access curve.
// The analytic POVM proof is source-theories PR #1601; no training or held-out data.
const assert=(p,m)=>{if(!p)throw Error(m)};
let panels=0,decoders=0,high=0,low=0,threshold=0;
for(let m=1;m<=7;m++)for(let n=1;n<=7;n++){
 const truths=[[0,0],...Array.from({length:m},(_,i)=>[i+1,0]),...Array.from({length:n},(_,i)=>[0,i+1])];
 const out=Array.from({length:(m+1)*(n+1)},(_,i)=>[Math.floor(i/(n+1)),i%(n+1)]);
 for(const [d,D] of [[0,1],[1,5],[1,2],[1,1],[7,6],[3,2],[2,1],[8,1]]){
  let opt=-1;
  for(const a of out)for(const b of out){
   let score=truths.reduce((s,t,i)=>s+Math.max(Number(a[0]===t[0])+Number(a[1]===t[1]),Number(b[0]===t[0])+Number(b[1]===t[1]))*(i?D:d),0);
   opt=Math.max(opt,score);decoders++;
  }
  assert(opt===D*(m+n)+d+Math.max(2*D,d+D),'classical optimum');panels++;
 }
}
for(let D=1n;D<=120n;D++)for(let A=0n;A<=D;A++){
 if(10n*A>=7n*D){
  const slack=(5n*D-3n*A)**2n*(2n*A-D)*D-16n*(D*D-A*A)*(2n*A-D)*D-4n*(A*A+2n*A*D-2n*D*D)**2n;
  assert(slack===(D-A)*(4n*A**3n-30n*A*A*D+55n*A*D*D-25n*D**3n)&&slack>=0n,'high-a slack');
  high++;
 }
 if(A*A+2n*A*D<=2n*D*D)for(let T=0n;T<=2n*D;T+=D/8n+1n){
  const corr=2n*(A*A+2n*A*D-2n*D*D)*T-(2n*A-D)*T*T;
  assert(corr<=0n,'low-a product');low++;
 }
 for(const K of [1n,2n,3n,5n,8n]){
  const weight=K*A; // d=K*A/D exact, denominator D
  const classical=weight<=D?2n*D:weight+D;
  const gap2=weight*weight+4n*D*D-classical*classical;
  assert((gap2>0n)===(weight>0n&&2n*weight<3n*D),'threshold');threshold++;
 }
}
console.log(JSON.stringify({panels,decoders,high,low,threshold}));
