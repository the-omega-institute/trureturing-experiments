// Exact BigInt independent arithmetic replay for Alekseyev et al. Conjecture 2.
const assert=(b,m)=>{if(!b)throw Error(m)};
const abs=x=>x<0n?-x:x;
function s3(n){let s=0;while(n>0){s+=n%3;n=Math.floor(n/3)}return s}
function v3(x){if(x===0n)return Infinity;let v=0;x=abs(x);while(x%3n===0n){v++;x/=3n}return v}
function choose(n,k){if(k<0||k>n)return 0n;let c=1n;k=Math.min(k,n-k);for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c}
function weighted(n,z,M=null){let b=1n,t=1n,S=0n;for(let k=0;k<=n;k++){S+=b**3n*t;if(M!==null)S%=M;if(k<n)b=b*BigInt(n-k)/BigInt(k+1);t*=z;if(M!==null)t%=M}return S}
let c={original:0,originalTerms:0,coefficients:0,coeffTerms:0,general:0,termDominance:0,exactDixon:0};
let fac=[1n];for(let n=1;n<=400;n++)fac.push(fac[n-1]*BigInt(n));
function gamma(n,j){const num=fac[n+j],den=fac[j]**3n*fac[n-2*j];assert(num%den===0n,"gamma integer");return num/den}
for(let n=0;n<=2000;n++){
 const m=Math.floor(n/2),d=n%2,expected=n%6===5?s3((n-1)/2)+1:s3(Math.floor((n+1)/2));
 assert(expected===s3(m)+d,"literal branch");
 const M=3n**BigInt(expected+1),v=weighted(n,2n,M);
 assert(v3(v)===expected,"original n="+n);c.original++;c.originalTerms+=n+1;
}
for(let n=0;n<=100;n++)for(let k=0;k<=n;k++){
 let S=0n;for(let j=0;j<=Math.min(k,n-k);j++){S+=gamma(n,j)*choose(n-2*j,k-j);c.coeffTerms++}
 assert(S===choose(n,k)**3n,"coefficient identity");c.coefficients++;
}
for(let n=0;n<=100;n++)for(let z=-28;z<=29;z++)if((z+1)%3===0&&z!==-1){
 const Z=BigInt(z),m=Math.floor(n/2),d=n%2,h=v3(1n+Z),v=s3(m)+d*h;
 const actual=weighted(n,Z);assert(v3(actual)===v,"general n,z="+n+","+z);
 let G=0n;
 for(let r=0;r<=m;r++){
  const j=m-r,C=gamma(n,j),term=C*Z**BigInt(j)*(1n+Z)**BigInt(2*r+d);
  assert(v3(C)>=s3(m-r),"factorial valuation bound");
  assert(r===0?v3(term)===v:v3(term)>=v+r,"unique leading term");
  G+=term;c.termDominance++;
 }
 assert(actual===G,"expanded actual value");c.general++;
}
for(let n=0;n<=100;n++){
 const actual=weighted(n,-1n),m=Math.floor(n/2);
 assert(actual===(n%2===1?0n:(-1n)**BigInt(m)*fac[3*m]/fac[m]**3n),"Dixon at -1");
 c.exactDixon++;
}
console.log(JSON.stringify(c));