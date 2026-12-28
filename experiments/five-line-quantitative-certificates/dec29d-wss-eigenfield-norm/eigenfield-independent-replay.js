// Independent arithmetic controls of uniformizer different and trace/norm ladder.
const ck=x=>{if(!x)throw Error('failure')}, vp=(a,p)=>{if(a===0n)return 100000;let v=0;while(a%p===0n){v++;a/=p}return v};
let seed=2217,rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n},C={polynomials:0,different:0,trace:0,deepNorm:0,deepNormEquality:0,discriminant:0};
function det(A){A=A.map(x=>x.slice());let n=A.length,s=1n,d=1n;for(let k=0;k<n-1;k++){let r=k;while(r<n&&A[r][k]===0n)r++;if(r===n)return 0n;if(r!==k){[A[r],A[k]]=[A[k],A[r]];s=-s}let v=A[k][k];for(let i=k+1;i<n;i++){for(let j=k+1;j<n;j++){let x=A[i][j]*v-A[i][k]*A[k][j];ck(x%d===0n);A[i][j]=x/d}A[i][k]=0n}d=v}return s*A[n-1][n-1]}
function mul(a,b,f){let e=f.length-1,c=Array(2*e-1).fill(0n);for(let i=0;i<e;i++)for(let j=0;j<e;j++)c[i+j]+=a[i]*b[j];for(let k=c.length-1;k>=e;k--)for(let i=0;i<e;i++)c[k-e+i]-=c[k]*f[i];return c.slice(0,e)}
function mat(a,f){let e=f.length-1,cols=Array.from({length:e},(_,i)=>mul(a,Array.from({length:e},(_,j)=>BigInt(i===j)),f));return Array.from({length:e},(_,i)=>cols.map(c=>c[i]))}
for(let p0 of [3,7,11])for(let e=2;e<=10;e++)for(let panel=0;panel<4;panel++){
 let p=BigInt(p0),f=Array.from({length:e},()=>p*BigInt(rnd(2*p0+1)-p0));f[0]=p*BigInt(1+rnd(p0-1));f.push(1n);
 let delta=Math.min(...Array.from({length:e},(_,j)=>e*vp(BigInt(j+1)*f[j+1],p)+j));
 ck(delta>=e-1&&delta<=e-1+e*vp(BigInt(e),p));C.different++;
 let deriv=Array.from({length:e},(_,j)=>BigInt(j+1)*f[j+1]);ck(vp(det(mat(deriv,f)),p)===delta);C.discriminant++;
 // Newton sums use characteristic polynomial, independently from multiplication operator traces.
 let tr=[BigInt(e)];
 for(let j=1;j<=4*e;j++){let s=0n;for(let i=1;i<=Math.min(j-1,e);i++)s+=f[e-i]*tr[j-i];if(j<=e)s+=BigInt(j)*f[e-j];tr.push(-s)}
 let beta=Array.from({length:e},(_,i)=>BigInt(i===1)),b=Array.from({length:e},(_,i)=>BigInt(i===0));
 for(let j=0;j<=3*e;j++){
   let floor=Math.floor((j+delta)/e);ck(Math.min(...tr.slice(j,j+e).map(v=>vp(v,p)))===floor);C.trace++;
   if(j>e/(p0-1)){
    let a=b.slice();a[0]+=1n;let v=vp(det(mat(a,f))-1n,p);ck(v>=floor);C.deepNorm++;if(v===floor)C.deepNormEquality++;
   }
   b=mul(b,beta,f)
 }C.polynomials++;
}
console.log(C);
