const ck=(b)=>{if(!b)throw Error("compatibility")};const abs=x=>x<0n?-x:x; const gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function det(A){if(!A.length)return 1n;let a=A.map(r=>r.slice()),z=1n,s=1n;for(let k=0;k+1<a.length;k++){let t=k;while(t<a.length&&!a[t][k])t++;if(t===a.length)return 0n;if(t!==k){[a[k],a[t]]=[a[t],a[k]];s=-s}let p=a[k][k];for(let i=k+1;i<a.length;i++){for(let j=k+1;j<a.length;j++){let v=a[i][j]*p-a[i][k]*a[k][j];ck(v%z===0n);a[i][j]=v/z}a[i][k]=0n}z=p}return s*a.at(-1).at(-1)}
function* choose(n,k,i=0,a=[]){if(!k){yield a;return}for(let j=i;j<=n-k;j++)yield* choose(n,k-1,j+1,[...a,j])}
let cases=0,panels=0;
for(let s=2;s<=4;s++)for(let c=1;c<=4;c++)for(let B=1n;B<=20n;B++)for(let d=1n;d<=B;d++){
 let r=s+c,N=2*s+c+1,D=Array.from({length:r},()=>Array(N).fill(0n));
 for(let j=0;j<2;j++){D[0][j]=d;D[1][j]=-B;D[1][2+j]=1n}
 for(let i=2;i<s;i++)for(let j=0;j<2;j++)D[i][2*i+j]=1n;
 for(let i=0;i<c;i++)D[s+i][2*s+i]=1n;D[0][N-1]=D[s][N-1]=1n;
 let mx=0n,g=0n,values=new Set();for(let pick of choose(N,r)){let v=abs(det(D.map(row=>pick.map(i=>row[i]))));g=gcd(g,v);if(v>mx)mx=v;values.add(String(v));panels++}
 ck(mx===B&&g===1n&&[...values].every(v=>[0n,1n,d,B].includes(BigInt(v))));
 const den=2n*d,y=[1n,1n-B/d,...Array(s-2).fill(1n),...Array(c).fill(0n)],x=[1n,1n,d+B%d,d+B%d,...Array(2*(s-2)).fill(d),...Array(c+1).fill(0n)];
 ck(x.slice(0,2*s).every(v=>0n<v&&v<den));for(let i=0;i<r;i++)ck(D[i].reduce((a,b,j)=>a+b*x[j],0n)===den*y[i]);for(let j=0;j<N;j++)ck(D.slice(s).reduce((a,row)=>a+row[j],0n)===(j<2*s?0n:1n));cases++}
console.log("PASS",{cases,panels});