// Pure local-field arithmetic controls for the primary golden radical theorem.
// These are group/permutation/discriminant arithmetic, not field ramification computation.
"use strict";
const A=(t,msg)=>{if(!t)throw Error(msg)};
const pwr=(p,n)=>p**BigInt(n);
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
function vp(a,p){a=a<0n?-a:a;A(a!==0n,"zero valuation");let v=0;while(a%p===0n){a/=p;v++}return v}
function bareiss(M){M=M.map(r=>r.slice());let prev=1n,sg=1n;for(let k=0;k<M.length-1;k++){let j=k;while(j<M.length&&M[j][k]===0n)j++;if(j===M.length)return 0n;if(j!==k){[M[j],M[k]]=[M[k],M[j]];sg=-sg}let pivot=M[k][k];for(let i=k+1;i<M.length;i++){for(let l=k+1;l<M.length;l++){let v=M[i][l]*pivot-M[i][k]*M[k][l];A(v%prev===0n,"Bareiss exact");M[i][l]=v/prev}M[i][k]=0n}prev=pivot}return sg*M[M.length-1][M.length-1]}
function resultant(f,g){let r=f.length-1,s=g.length-1,N=r+s,M=Array.from({length:N},()=>Array(N).fill(0n));for(let i=0;i<s;i++)for(let j=0;j<=r;j++)M[i][i+j]=f[j];for(let i=0;i<r;i++)for(let j=0;j<=s;j++)M[s+i][i+j]=g[j];return bareiss(M)}
let determinant=0;for(const p0 of [3,5,7,11,13])for(let j=1;p0**j<=27;j++)for(const a of [1,2,-1]){const p=BigInt(p0),q=p0**j;let f=Array(q+1).fill(0n),g=Array(q).fill(0n);f[0]=1n;f[q]=-(1n+BigInt(a)*p);g[0]=BigInt(q);const d=resultant(f,g);A(vp(d,p)===j*q,"Eisenstein different exponent / resultant");determinant++}
let panels=0,groups=0,actions=0,normal=0,conductor_rows=0,relative=0,discriminant=0,triangular=0;
for(const p0 of [3,5,7,11,13,17,19])for(let n=1;n<=4;n++)for(let m=0;m<=n;m++){
 const p=BigInt(p0),N=pwr(p,n),M=pwr(p,m),e=(p-1n)*pwr(p,n-1),ord=e*M;
 // Arithmetic-only check of all intervals, suitable for high levels.
 let breaks=Array.from({length:m},(_,j)=>BigInt(j)*(p-1n)+1n);
 let cj=Array.from({length:n-1},(_,j)=>BigInt(j+1)*(p-1n));
 let xs=[...new Set([0n,...breaks,...cj])].sort((a,b)=>a<b?-1:1);
 let sumAbs=(ord-1n)*(p-1n);let D=Array.from({length:m},(_,j)=>(pwr(p,j+1)-1n)*(p-1n));
 let enumerate=ord<=25000n&&M<=400n;
 for(let q=1;q<xs.length;q++){
  const lo=xs[q-1],hi=xs[q],mid2=lo+hi;
  let h=breaks.filter(x=>2n*x<mid2).length;
  let i=Number((mid2+2n*(p-1n)-1n)/(2n*(p-1n)));i=Math.min(i,n);
  let hs=pwr(p,h),cs=pwr(p,i),count=pwr(p,m-h+n-i);
  A((ord%count)===0n,"group index integral");
  sumAbs+=(hi-lo)*(ord/count)*(count-1n);
  let actual=null;
  if(enumerate){
    actual=[];for(let b=0n;b<M;b+=hs)for(let c=1n;c<N;c+=cs)actual.push([b,c]);
    A(BigInt(actual.length)===count,"actual group size");
    groups+=actual.length;
    // Conjugation by translation one, scale two, scale 1+p, literal inverses by input divisibility.
    for(const [b,c] of actual){
      A((b+1n-c)%hs===0n && (2n*b)%hs===0n&&((1n+p)*b)%hs===0n,"affine normality");
      A((c-1n)%hs===0n,"linear component normality constraint");normal+=4;
    }
  }
  for(let j=1;j<=m;j++){
    const qj=pwr(p,j),orbitCount=pwr(p,Math.min(h,j));
    if(actual!==null){
      let seen=new Set(),c0=0n;
      for(let x=0n;x<qj;x++)if(!seen.has(x)){
        c0++;for(const [b,c] of actual){seen.add((b+c*x)%qj);actions++;}
      }
      A(c0===orbitCount && BigInt(seen.size)===qj,"literal root orbits");
    }
    D[j-1]+=(hi-lo)*(qj-orbitCount);conductor_rows++;
  }
 }
 for(let j=1;j<=m;j++){
    A(D[j-1]===BigInt(j)*pwr(p,j)*(p-1n),"permutation conductor-discriminant");
    const prev=j===1?0n:D[j-2]-(pwr(p,j-1)-1n)*(p-1n);
    const now=D[j-1]-(pwr(p,j)-1n)*(p-1n);
    A(now-prev===(p-1n)*pwr(p,j-1)*breaks[j-1],"triangular inversion");triangular++;
 }
 let prevU=0n,prevL=0n,relativeDifferent=M-1n,characters=0n;
 for(let j=1;j<=m;j++){
    // Direct cyclotomic Herbrand sum through b_j, and lower different sum.
    let num=0n;
    for(let a=1;a<=n;a++){
      const low=BigInt(a-1)*(p-1n),high=BigInt(a)*(p-1n),limit=breaks[j-1]<high?breaks[j-1]:high;
      if(limit>low)num+=(limit-low)*(p-1n)*pwr(p,a-1);
    }
    A(num%(p-1n)===0n,"Herbrand fraction");
    const u=num/(p-1n);A(u===2n*pwr(p,j-1)-1n,"relative upper jump");
    const ell=prevL+(u-prevU)*pwr(p,j-1);
    A(ell===1n+2n*p*(pwr(p,2*j-2)-1n)/(p+1n),"relative lower jump");
    relativeDifferent+=(ell-prevL)*(pwr(p,m-j+1)-1n);
    characters+=(pwr(p,j)-pwr(p,j-1))*(u+1n);
    prevU=u;prevL=ell;relative++;
 }
 const close=2n*(pwr(p,2*m)-1n)/(p+1n);
 A(relativeDifferent===close && characters===close,"two different sums");
 A(sumAbs===(p-1n)*(M*pwr(p,n-1)*(BigInt(n)*(p-1n)-1n)+close),"absolute different and transitivity");discriminant++;
 panels++;
}
console.log(JSON.stringify({determinant,panels,groups,actions,normal,conductor_rows,triangular,relative,discriminant}));
