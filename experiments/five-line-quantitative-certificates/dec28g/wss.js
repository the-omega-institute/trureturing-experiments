// Exact benign arithmetic replay for §17, no WSS prime search or proof by samples.
const W=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
const chi=[0,1,-1,-1,1], mod=(x,m)=>(x%m+m)%m;
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
function inv(a,m){a=mod(a,m);let b=m,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}if(a!==1n)throw Error("not unit");return mod(x,m)}
function pow(a,e,m){let r=1n;for(a=mod(a,m);e>0n;e>>=1n,a=a*a%m)if(e&1n)r=r*a%m;return r}
function vp(a,p){if(!a)return Infinity;let r=0;while(a%p===0n){a/=p;r++}return r}
function choose(n,k){if(k>n)return 0n;let a=1n;for(let i=1n;i<=k;i++)a=a*(n-i+1n)/i;return a}
function F(n){let a=0n,b=1n;for(let i=0n;i<n;i++)[a,b]=[b,a+b];return a}
function rat(n,d=1n){if(!d)throw Error("0 denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]}
const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]);
function residue(a,p,k){const M=p**BigInt(k);if(a[1]%p===0n)throw Error("not integral");return mod(a[0]*inv(a[1],M),M)}
let counts={block:0,distribution:0,momentRows:0,momentPanels:0,halfPair:0,measureRows:0,asinhTerms:0,precisionCoherence:0,syntheticCorrection:0,bernoulli:0,coefficient:0,coefficientRows:0};
function check(b,k){if(!b)throw Error("FAIL "+k);counts[k]++}
function w(M,b){return BigInt(W[Number(M%5n)][Number(b%5n)])}
function c(x){return BigInt(chi[Number(x%5n)])}
function exactAsinh(p,Fq,sign,k){let a=rat(0n);for(let j=0;j<k;j++){let J=BigInt(j),x=rat(sign*Fq*(-1n)**J*choose(2n*J,J)*5n**J*Fq**(2n*J),p*16n**J*(2n*J+1n));check(vp(x[0],p)>=vp(x[1],p),"asinhTerms");a=add(a,x)}return residue(a,p,k)}
for(let m=1;m<5;m++)for(let b=0;b<5;b++){
 let s=0,t=0;for(let j=0;j<5;j++){let a=(b+m*j)%5,jp=0;while((b+m*jp)%5!==3*a%5)jp++;s+=chi[a]*j;t+=chi[a]*(j-jp)}
 check(s===-5*W[m][b]&&t===-10*W[m][b],"block");
 for(let r=1;r<=64;r++)if(r%5){let q=0;for(let t=0;t<r;t++)q+=W[(r*m)%5][(b+t*m)%5];check(q===W[m][b],"distribution")}
}
const panels=[[3,10],[7,6],[11,4],[13,4],[17,3],[19,3],[23,3],[29,3],[31,3],[41,2],[43,2],[47,2]];
for(const [pp,K] of panels){const p=BigInt(pp),sign=c(p),Fq=F(p-sign),d=vp(Fq,p);if(d<1)throw Error("Binet");
 let prior=0n;for(let k=1;k<=K;k++){const M=p**BigInt(k);let a=0n,b=0n,raw=0n;
  for(let x=1n;x<M;x++)if(x%p){let i=inv(x,M),weight=w(M,x);a=mod(a+weight*i,M);if(x*2n<M)b=mod(b+2n*weight*i,M);counts.momentRows++;
   // Literal CRT regularized measure: c_p=1, c_5=2, paired residue a'=3a mod 5.
   let s=0n;for(let j=0n;j<5n;j++){let y=x+M*j,jp=0n;while(mod(x+M*jp,5n)!==mod(3n*y,5n))jp++;s+=c(y)*(j-jp)}
   check(s===-10n*weight,"measureRows");raw=mod(raw-s*i*inv(10n,M),M);
  }
  check(a===raw&&a===exactAsinh(p,Fq,sign,k),"momentPanels");
  check(a===b,"halfPair");if(k>1)check(mod(a,M/p)===prior,"precisionCoherence");prior=a;
 }
}
// Synthetic principal depths only; no alternate actual golden primes.
for(const pp of [3,7,11,13,17,19]){const p=BigInt(pp);for(let d=1;d<=5;d++)for(let u=1n;u<9n;u++)if(u%p){let f=p**BigInt(d)*u,k=3*d+3, M=p**BigInt(k),f0=f/p;
 let a=exactAsinh(p,f,1n,k), expected=3*d-1-(p===3n?1:0);
 check(vp(mod(a-f0,M),p)===expected,"syntheticCorrection");
}}
// Generalized Bernoulli interpolation independently by rational Bernoulli recurrence.
const B=[rat(1n)];for(let n=1n;n<=110n;n++){let s=rat(0n);for(let j=0n;j<n;j++)s=add(s,mul(rat(choose(n+1n,j)),B[Number(j)]));B.push(mul(rat(-1n,n+1n),s))}
function Bchi(n){let s=rat(0n);for(let j=0n;j<=n;j++){let moment=0n;for(let a=1n;a<5n;a++)moment+=c(a)*a**(n-j);let term=mul(rat(choose(n,j)*moment*(j?5n**(j-1n):1n),j?1n:5n),B[Number(j)]);s=add(s,term)}return s}
for(const pp of [3,7,11,13,17,19,23,29,31,41,43,47]){const p=BigInt(pp),sign=c(p),Fq=F(p-sign);for(let k=1;k<=5;k++){let n=(p-1n)*p**BigInt(k-1);if(n>110n)break;let v=mul(rat(-(1n-sign*p**(n-1n)),n),Bchi(n));check(residue(v,p,k)===exactAsinh(p,Fq,sign,k),"bernoulli")}}
// Finite coefficient moments: compare two successive precision levels of the exact measure.
// ell(b) modulo p^r from expansion of the principal-unit power (small controls only).
function ellTable(p,r){let m=p**BigInt(r+1),N=p**BigInt(r),base=pow(1n+p,p-1n,m),cur=1n,out=new Map();for(let e=0n;e<N;e++){out.set(cur,e);cur=cur*base%m}return out}
function coeff(p,k,j,R){let M=p**BigInt(R),N=p**BigInt(k),m=p**BigInt(R),T=ellTable(p,R-1),s=0n;for(let b=1n;b<M;b++)if(b%p){let e=T.get(pow(b,p-1n,m));if(e===undefined)throw Error("ell table");s=mod(s+w(M,b)*inv(b,N)*choose(e,BigInt(j)),N);counts.coefficientRows++}return s}
for(let pp of [3,7,11,13]){let p=BigInt(pp);for(let k=1;k<=2;k++)for(let j=0;j<=7;j++){let r=k+1,t=BigInt(j);while(t>=p){r++;t/=p}if(p**BigInt(r+1)>100000n)continue;check(coeff(p,k,j,r)===coeff(p,k,j,r+1),"coefficient")}}
console.log(JSON.stringify(counts));
