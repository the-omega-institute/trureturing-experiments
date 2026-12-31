"use strict";
// Exact controls for all-subsets standard MUB support inequality.
// Count cyclotomic amplitudes using residue histograms; for prime p
// a polynomial of degree <p vanishes at omega iff all coefficients equal.
const assert=(p,m)=>{if(!p)throw Error(m)};
const mod=(n,p)=>(n%p+p)%p;
function zero(c){return c.every(x=>x===c[0])}
const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43];
let bases=0,amp=0,subsetSizes=0,momentCases=0,budgetCases=0;
for(const p of primes){
 for(let a0=-1;a0<p;a0++){
  const ss=[];
  for(let a=-1;a<p;a++){
   let support=0;
   for(let b=0;b<p;b++){
    const c=Array(p).fill(0);
    // psi is e_0-e_1 if a0=-1, otherwise phi_(a0,0)-phi_(a0,1).
    // Omit harmless common nonzero scalar for each measurement.
    if(a0===-1){
      if(a===-1){if(b===0)c[0]++;if(b===1)c[0]--;}
      else{c[0]++;c[mod(-a-b,p)]--;}
    }else if(a===-1){
      c[mod(a0*b*b,p)]++;c[mod(a0*b*b+b,p)]--;
    }else{
      for(let x=0;x<p;x++){
       const z=mod((a0-a)*x*x-b*x,p);
       c[z]++;c[mod(z+x,p)]--;
      }
    }
    if(!zero(c))support++;amp++;
   }
   assert(support===(a===a0?2:p-1),"actual attained support profile");
   ss.push(support);bases++;
  }
  for(let m=2;m<=p+1;m++){assert(2+(m-1)*(p-1)===(m-1)*p-m+3,"any subset including anchor");subsetSizes++;}
 }
 if(p===3)continue;
 for(let k=2;k<=p-1;k++){
  let r=Math.floor(k/2),cover=new Set;
  for(let j=0;j<=r;j++)for(let d=j;d<=2*j;d++)cover.add(d);
  for(let d=0;d<k;d++)assert(cover.has(d),"moment coverage");
  momentCases++;
  if(k%2===0){let s=new Set;for(let j=0;j<r;j++)for(let d=j;d<=2*j;d++)s.add(d);
   assert(s.has(k-2)&&!s.has(k-1)&&r+(r-1)===k-1,"B-leading monomial closes last moment");momentCases++;
  }
  // Check integer budgets for all possible n and number q of selected finite slopes;
  // each common-root multiplicity sums to <= relevant polynomial degree.
  for(let q=1;q<=p;q++)for(let n=0;n<=r;n++){
   if(n>=1){let Bmax=q+2*(n-1);assert(Bmax<=k+q-2,"B nonzero");budgetCases++}
   if(k%2===0&&n===r)continue; // prohibited B=0 by moment contradiction.
   let Amax=q+2*n;assert(Amax<=k+q-(k%2===0?2:1),"B zero");assert(2*n<=p-3,"jet availability");budgetCases++;
  }
 }
}
console.log(JSON.stringify({primes,actualBasisProfiles:bases,cyclotomicAmplitudes:amp,attainedSubsetSizes:subsetSizes,momentCases,budgetCases,status:"PASS"}));
