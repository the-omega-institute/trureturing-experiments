// Exact author controls for actual intrinsic rank-one free-face period compatibility.
const ck=(b)=>{if(!b)throw Error("defect compatibility")};
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const abs=x=>x<0n?-x:x;
function det(A){if(!A.length)return 1n;let a=A.map(r=>r.slice()),z=1n,s=1n;for(let k=0;k+1<a.length;k++){let t=k;while(t<a.length&&!a[t][k])t++;if(t===a.length)return 0n;if(t!==k){[a[k],a[t]]=[a[t],a[k]];s=-s}let p=a[k][k];for(let i=k+1;i<a.length;i++){for(let j=k+1;j<a.length;j++){let v=a[i][j]*p-a[i][k]*a[k][j];ck(v%z===0n);a[i][j]=v/z}a[i][k]=0n}z=p}return s*a.at(-1).at(-1)}
let witnesses=0,panels=0,excluded=0,rank2=0;
for(let B=1;B<=50;B++)for(let d=1;d<=B;d++){
 let b=BigInt(B),p=BigInt(d),ok=b%p===0n||gcd(b,p)===1n;
 if(!ok){excluded++;continue}
 for(let c=1;c<=7;c++){
  let W=b%p===0n?b/p:1n,L=b%p===0n?1n:b,r=c+1,N=c+3;
  let D=Array.from({length:r},()=>Array(N).fill(0n));
  D[0][0]=p;D[0][1]=p*W;for(let i=1;i<=c;i++)D[i][i+1]=1n;D[0][N-1]=L;D[1][N-1]=1n;
  let mn=0n,mx=0n;
  // Exactly r=N-2: enumerate all full panels by the two omitted columns.
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let v=abs(det(D.map(row=>row.filter((_,k)=>k!==i&&k!==j))));mn=gcd(mn,v);if(v>mx)mx=v;panels++}
  ck(mn===1n&&mx===b);
  // Positive unit box witness numerator (1,1,0,...) over denominator d(1+W);
  // sum of vertical coefficients is zero on exactly the first two, positive on every forced column.
  const den=p*(1n+W);ck(den>1n);
  for(let i=0;i<r;i++)ck(D[i][0]+D[i][1]===(i===0?den:0n));
  for(let j=0;j<N;j++)ck((D.slice(1).reduce((sum,row)=>sum+row[j],0n)===0n)===(j<2));
  ck(gcd(D[0][0],D[0][1])===p);witnesses++;
 }
}
// Independent general rank-two sanity check: primitive free line horizontal,
// exactly two forced columns. Surjectivity iff all full minors gcd1.
// Vary signs, contents, heights and horizontal offsets without constructing a special sharp family.
for(let t=1n;t<=10n;t++)for(let a=-3n;a<=3n;a++)for(let b=1n;b<=3n;b++)if(gcd(a,b)===1n)
for(let x=-3n;x<=3n;x++)for(let y=-3n;y<=3n;y++)for(let u=1n;u<=3n;u++)for(let v=1n;v<=3n;v++){
 let M=[0n,abs(t*a*u),abs(t*a*v),abs(t*b*u),abs(t*b*v),abs(x*v-y*u)],g=M.reduce(gcd,0n);
 if(g!==1n)continue;
 for(let d=1n;d<=t;d++)if(t%d===0n)for(let B of M)if(B>0n){ck(B%d===0n||gcd(B,d)===1n);rank2++}
}
console.log("PASS",{witnesses,panels,excluded,rank2});
