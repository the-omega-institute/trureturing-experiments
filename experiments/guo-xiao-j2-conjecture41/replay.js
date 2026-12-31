
const assert=(c,msg)=>{if(!c)throw new Error(msg)};
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true};
const mod=(a,p)=>((a%p)+p)%p;
function pow(a,e,p){a=mod(a,p);if(e<0)return pow(pow(a,p-2,p),-e,p);let v=1;while(e){if(e%2)v=v*a%p;a=a*a%p;e=Math.floor(e/2)}return v}
const pf=d=>Array.from({length:d-1},(_,i)=>i+2).filter(x=>d%x===0&&prime(x));
function field(n,d){let k=Math.floor(50*n/d)+1;while(!prime(k*d+1))k++;const p=k*d+1;for(let a=2;a<p;a++){const z=pow(a,k,p);if(pf(d).every(l=>pow(z,d/l,p)!==1)){assert(pow(z,d,p)===1,"root order");return [p,z]}}throw new Error("root not found")}
function rootEval(n,d){const [p,z]=field(n,d);const mul=(a,b)=>[a[0]+b[0],mod(a[1]*b[1],p)];
const inv=a=>{assert(a[1]!==0,"leading zero");return [-a[0],pow(a[1],p-2,p)]};
const one=[0,1];function f(e){assert(e!==0,"identically zero factor");if(e%d===0)return[1,mod(-e*pow(z,e-1,p),p)];return[0,mod(1-pow(z,e,p),p)]}
function P(b,c,L){let out=one;if(L>=0){for(let j=0;j<L;j++)out=mul(out,f(b+c*j));}else{for(let j=L;j<0;j++)out=mul(out,inv(f(b+c*j)));}return out}
const qint=e=>e===0?null:mul(f(e),inv(f(1)));
const prod=(...args)=>args.reduce(mul,one);
const div=(a,b)=>mul(a,inv(b));
function normalized(x,j){const qi=qint(6*j+4*x+1);if(qi===null)return null;
return prod(qi,[0,pow(z,j*j,p)],P(1,2,j),P(1,2,j+2*x),P(2,4,j+x),inv(P(4,4,j)),inv(P(4,4,j+x)),inv(P(4,4,j+x)),inv(P(2,4,x)))}
function scalar(t,a){const A=prod(P(1,2,t*d),P(1,2,(t+2*a)*d),P(2,4,(t+a)*d));const B=prod(P(4,4,t*d),P(4,4,(t+a)*d),P(4,4,(t+a)*d),P(2,4,a*d));return div(A,B)}
return {p,z,normalized,scalar}}
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const Rat=(a,b=1n)=>{assert(b!==0n,"zero rational denominator");const g=gcd(a,b);return b>0n?[a/g,b/g]:[-a/g,-b/g]};
const O=[1n,1n],Z=[0n,1n];const neg=a=>[-a[0],a[1]];
const sum=(a,b)=>Rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const mul=(a,b)=>{const g=gcd(a[0],b[1]),h=gcd(b[0],a[1]);return Rat(a[0]/g*(b[0]/h),a[1]/h*(b[1]/g))};
const inv=a=>Rat(a[1],a[0]);
const power=(q,e)=>e>=0?Rat(q**BigInt(e)):Rat(1n,q**BigInt(-e));
function poch(q,b,c,L){let r=O;for(let j=0;j<L;j++)r=mul(r,sum(O,neg(power(q,b+c*j))));return r}
let negativeRationalPanels=0,rationalTerms=0;
for(let L=0;L<=20;L++)for(const q of [2n,3n]){
 let total=Z;for(let v=0;v<=L;v++){
 const qi=mul(sum(O,neg(power(q,6*v-2*L))),inv(sum(O,neg(power(q,1)))));
 const args=[qi,poch(q,-2*L,2,v),poch(q,2*L+2,2,v),poch(q,2,4,v),inv(poch(q,4,4,v)),inv(poch(q,4,4,v)),inv(poch(q,2-4*L,4,v)),power(q,v*v-(2*L+1)*v)];
 total=sum(total,args.reduce(mul,O));rationalTerms++;
 }assert(total[0]===0n,"Rahman negative exact rational failure L="+L);negativeRationalPanels++;
}
let panels=0,terms=0,positiveSupport=0,negativeSupport=0,emptySupport=0,priorExcluded=0,blockChecks=0,scalarChecks=0,nonzeroNegativeBlocks=0;
for(let n=3;n<=125;n+=2){const m=(n-1)/2;
 for(let d=3;d<=n;d+=2){if(n%d!==0)continue;const h=(d-1)/2;const {p,z,normalized,scalar}=rootEval(n,d);
 for(let s=0;s<=Math.floor(m/3);s++){const x=3*s,a=Math.floor((x+h)/d),r=x-a*d;assert(-h<=r&&r<=h,"centered residual");
 const lo=r>=0?0:-r,hi=r>=0?h-2*r:h;
 if(lo>hi)emptySupport++;else if(r>=0)positiveSupport++;else negativeSupport++;
 if(6*s>=pf(n)[0])priorExcluded++;
 let all=0,block=0;
 for(let j=0;j<=m;j++){
  let t=Math.floor(j/d),u=j%d,v=normalized(x,j);assert(v!==null,"actual qinteger identically zero");
  const f=z=>Math.floor(z/d);
  const w=f(u+h)+f(u+2*r+h)+f(u+r+h)-2*f(u+r);
  const eps=(6*u+4*r+1)%d===0?1:0;
  assert(v[0]===w+eps&&v[0]>=0,"valuation mismatch "+[n,d,s,j,r,v,w,eps]);
  assert((w===0)===(u>=lo&&u<=hi),"support classification mismatch");
  let val=v[0]===0?v[1]:0;
  if(u>=lo&&u<=hi){
   const base=normalized(r,u);
   const c=scalar(t,a);assert(c[0]===0,"scale val not zero");
   const bv=base===null?0:base[0]===0?base[1]:0;
   assert(val===mod(c[1]*bv,p),"scale mismatch "+[n,d,s,j,r,val,c,bv]);
   scalarChecks++;if(r<0&&val!==0)nonzeroNegativeBlocks++;
  }
  block=mod(block+val,p);all=mod(all+val,p);terms++;
  if(u===d-1||j===m){assert(block===0,"block nonzero "+[n,d,s,j,r,block]);block=0;blockChecks++}
 }
 assert(all===0,"normalized sum nonzero "+[n,d,s]);panels++;
 }}}
(typeof text==="function"?text:console.log)({negativeRationalPanels,rationalTerms,panels,terms,positiveSupport,negativeSupport,emptySupport,priorExcluded,blockChecks,scalarChecks,nonzeroNegativeBlocks});
