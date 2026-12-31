
const V=[[-1,0,0,0,0,0,-1],[-1,1,0,0,2,0,-2],[-1,0,1,1,0,2,-1],[1,-1,-1,1,0,2,0],[3,-1,-1,2,1,4,1]];
const W=[5n,-1n,-1n,-3n,2n]; // Twice affine weights.
function assert(c,msg){if(!c)throw new Error(msg)}
assert(W.reduce((a,b)=>a+b,0n)===2n,"weight sum");
for(let j=0;j<7;j++)assert(V.reduce((s,v,k)=>s+BigInt(v[j])*W[k],0n)===0n,"shift cancellation "+j);
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const rat=(a,b=1n)=>{assert(b!==0n,"zero rational denom");const g=gcd(a,b);return b>0n?[a/g,b/g]:[-a/g,-b/g]};
const R1=[1n,1n],R0=[0n,1n];
const plus=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const neg=a=>[-a[0],a[1]];
const mul=(a,b)=>{const g=gcd(a[0],b[1]),h=gcd(b[0],a[1]);return rat(a[0]/g*(b[0]/h),a[1]/h*(b[1]/g))};
const inv=a=>rat(a[1],a[0]);
const rationalPower=(q,e)=>e>=0?rat(q**BigInt(e)):rat(1n,q**BigInt(-e));
function sumFormula(n,v,power,one,zero,add,minus,times,invert){
 const m=(n-1)/2;
 function poch(e,sign,length){const t=[one];for(let k=0;k<length;k++)t.push(times(t[k],add(one,sign===1?minus(power(e+2*k)):power(e+2*k))));return t}
 const [a,b,c,d,g,h,f]=v;
 const A=poch(1+a*n,1,2*m),B=poch(1+b*n,1,m),C=poch(1+c*n,1,m),D=poch(1+d*n,-1,m),G=poch(2+g*n,1,m),H=poch(2+h*n,1,m),F=poch(2+f*n,-1,m),Q=poch(2,1,m);
 let total=zero;
 for(let i=0;i<=m;i++)for(let j=0;j<=m;j++){
 const numerator=times(times(times(A[i+j],B[i]),times(C[j],D[j])),power(2*i+2*j));
 const denominator=times(times(Q[i],G[i]),times(times(Q[j],H[j]),F[j]));
 total=add(total,times(numerator,invert(denominator)));
 }
 return total;
}
let rationalPanels=0,terms=0;
for(const n of [3,7,11,15,19])for(const q of [2n,3n])for(const v of V){
 const x=sumFormula(n,v,e=>rationalPower(q,e),R1,R0,plus,neg,mul,inv);
 assert(x[0]===0n,"nonzero rational exact deformation n="+n+",q="+q+",v="+v);
 rationalPanels++; terms+=((n+1)/2)**2;
}
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true}
function pow(a,e,p){a=((a%p)+p)%p;if(e<0)return pow(pow(a,p-2,p),-e,p);let r=1;while(e){if(e%2)r=r*a%p;a=a*a%p;e=Math.floor(e/2)}return r}
function properFactors(n){let out=[];for(let d=2;d<=n;d++)if(n%d===0&&prime(d))out.push(d);return out}
let dualPanels=0,dualTerms=0;
for(let n=3;n<=127;n+=4){
 let count=0;
 for(let k=1;count<3;k++){
  const p=k*n+1;if(!prime(p)||p===2)continue;
  const f=properFactors(n);let z=1;
  for(let a=2;a<p;a++){const b=pow(a,k,p);if(f.every(d=>pow(b,n/d,p)!==1)){z=b;break}}
  assert(z!==1&&pow(z,n,p)===1,"primitive root");
  const mod=x=>((x%p)+p)%p;
  const add=(a,b)=>[mod(a[0]+b[0]),mod(a[1]+b[1])],minus=a=>[mod(-a[0]),mod(-a[1])];
  const times=(a,b)=>[mod(a[0]*b[0]),mod(a[0]*b[1]+a[1]*b[0])];
  const invert=a=>{assert(a[0]!==0,"bad dual denominator");const v=pow(a[0],p-2,p);return[v,mod(-a[1]*v*v)]};
  const power=e=>[pow(z,e,p),mod(e*pow(z,e-1,p))];
  const vv=[[0,0,0,0,0,0,0],...V];
  for(const v of vv){
    const val=sumFormula(n,v,power,[1,0],[0,0],add,minus,times,invert);
    assert(val[0]===0&&val[1]===0,"dual nonzero n="+n+",p="+p+",v="+v+",val="+val);
    dualPanels++;dualTerms+=((n+1)/2)**2;
  }
  count++;
 }
}
(typeof text==="function"?text:console.log)({rationalPanels,rationalTerms:terms,dualPanels,dualTerms,affineCancellation:"PASS"});

/* Exact sharpness: cubic exponent fails already at n=7. */
{
 const n=7,p=29,z=16,mod=x=>((x%p)+p)%p;
 assert(pow(z,n,p)===1&&z!==1,"nonprimitive order7");
 const add=(a,b)=>a.map((x,i)=>mod(x+b[i])),minus=a=>a.map(x=>mod(-x));
 const times=(a,b)=>a.map((x,i)=>mod(a.slice(0,i+1).reduce((s,u,j)=>s+u*b[i-j],0)));
 const invert=a=>{assert(a[0]!==0,"bad triple denominator");const v=pow(a[0],p-2,p),res=[v];for(let i=1;i<3;i++)res.push(mod(-v*a.slice(1,i+1).reduce((s,u,j)=>s+u*res[i-1-j],0)));return res};
 const power=e=>[pow(z,e,p),mod(e*pow(z,e-1,p)),mod(e*(e-1)/2*pow(z,e-2,p))];
 const val=sumFormula(n,[0,0,0,0,0,0,0],power,[1,0,0],[0,0,0],add,minus,times,invert);
 assert(val.join(",")==="0,0,12","sharpness mismatch "+val);
 (typeof text==="function"?text:console.log)({sharpness:{n,p,z,val}});
}

/* Complementary even-m full Φ_n² evaluation. */
let count=0,evenTerms=0;
for(let n=5;n<=129;n+=4){let num=0;for(let k=1;num<3;k++){const p=k*n+1;if(!prime(p)||p===2)continue;const f=properFactors(n);let z=1;for(let a=2;a<p;a++){const b=pow(a,k,p);if(f.every(d=>pow(b,n/d,p)!==1)){z=b;break}}
const mod=x=>((x%p)+p)%p;const add=(a,b)=>[mod(a[0]+b[0]),mod(a[1]+b[1])],minus=a=>[mod(-a[0]),mod(-a[1])];const times=(a,b)=>[mod(a[0]*b[0]),mod(a[0]*b[1]+a[1]*b[0])];const invert=a=>{assert(a[0]!==0,"bad dual denominator");const v=pow(a[0],p-2,p);return[v,mod(-a[1]*v*v)]};const power=e=>[pow(z,e,p),mod(e*pow(z,e-1,p))];let t=(n-1)/4,R=[1,0];for(let r=0;r<t;r++)R=times(R,times(add([1,0],minus(power(2+4*r))),invert(add([1,0],minus(power(4+4*r))))));const rhs=times(power(t*(n+3)),times(R,R));const val=sumFormula(n,[0,0,0,0,0,0,0],power,[1,0],[0,0],add,minus,times,invert);assert(val.join()===rhs.join(),"even branch mismatch n="+n+" p="+p+" val="+val+" rhs="+rhs);count++;num++;evenTerms+=((n+1)/2)**2;}}
(typeof text==="function"?text:console.log)({evenBranchPanels:count,evenBranchTerms:evenTerms});
