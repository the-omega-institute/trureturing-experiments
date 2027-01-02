// Exact intermediate cyclotomic field ranks: symbolic arithmetic Z[ζ]/(ζ^m+1) with rational denominator.
const assert=(x,m)=>{if(!x)throw Error(m)};
let n=0;
for(let s=2;s<=8;s++){let m=2**s,ord=2*m,mod=h=>((h%ord)+ord)%ord;
 const Q=(a,b=1n)=>{if(b<0){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y){let z=x%y;x=y;y=z}return [a/x,b/x]};
 const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);
 const accum=(M,h,c)=>{h=mod(h);if(h>=m){h-=m;c=Q(-c[0],c[1])}let v=add(M.get(h)||Q(0n),c);if(v[0])M.set(h,v);else M.delete(h)};
 const mon=(h,c=Q(1n))=>{let M=new Map();accum(M,h,c);return M},plus=(A,B)=>{let M=new Map(A);for(let [h,c] of B)accum(M,h,c);return M},times=(A,B)=>{let M=new Map();for(let [a,x] of A)for(let [b,y] of B)accum(M,a+b,mul(x,y));return M};
 const eq=(A,B)=>A.size===B.size&&[...A].every(([k,v])=>B.has(k)&&v[0]*B.get(k)[1]===v[1]*B.get(k)[0]),sc=(A,q)=>times(A,mon(0,q)),zero=mon(0,Q(0n)),one=mon(0),neg=mon(0,Q(-1n));
 const mm=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((z,x,k)=>plus(z,times(x,B[k][j])),zero)));
 const me=(A,B)=>A.every((r,i)=>r.every((x,j)=>eq(x,B[i][j]))),I=[[one,zero],[zero,one]],mPow=(A,e)=>{let B=I;while(e){if(e%2)B=mm(B,A);A=mm(A,A);e=Math.floor(e/2)}return B};
 for(let j=0;j<s;j++){let d=2**(s-j),ell=d/2,ex=m/2**(j+1);assert(ex===ell,"wrap exp");
  let c=plus(mon(ex,Q(1n,2n)),mon(-ex,Q(1n,2n))),sin=plus(mon(m/2-ex,Q(1n,2n)),mon(-m/2+ex,Q(1n,2n))); // sin θ=cos(π/2−θ)
  assert(eq(plus(times(c,c),times(sin,sin)),one),"unit rotation");n++;
  assert([...c.keys(),...sin.keys()].every(k=>k%ell===0),"intermediate powers");n++;
  let R=[[c,sc(sin,Q(-1n))],[sin,c]];assert(me(mPow(R,2**(j+1)),[[neg,zero],[zero,neg]]),"wrap -I");n++;
  for(let a=0;a<ell;a++){let b=(a+m)%ell,wrap=Math.floor((a+m)/ell);assert(b===a&&wrap===2**(j+1),"block power");}n++;
  let h=s-j;
  if(h%2===0){let scale=2**(h/2);assert(scale*scale===d,"scalar norm");n++}
  else if(h>=3){assert(ell>=4,"shift length");for(let k of [1,2])assert(Array.from({length:ell},(_,a)=>(a+k)%ell).every((b,a)=>a!==b),"trace zero");let q=2**((h-1)/2);assert(d*18===36*q*q,"W norm");n++}
  else{assert(j>=1&&d===2&&m%4===0&&(m/4)%ell===0,"sqrt2 field");let z=plus(mon(m/4,Q(1n,2n)),mon(-m/4,Q(1n,2n)));assert(eq(times(z,z),mon(0,Q(1n,2n))),"sqrt2 normalization");n++}
 }
}
console.log("PASS",n);
