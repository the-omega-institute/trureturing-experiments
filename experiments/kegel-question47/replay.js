// Exact rational separator for the independent Weeks counterexample.
const gcd=(a,b)=>b?gcd(b,a%b):a;
const Q=(n,d=1n)=>{let g=gcd(n,d);return [n/g,d/g]};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),gt=(a,b)=>a[0]*b[1]>b[0]*a[1];
let bracket=j=>sub(Q(1n,(3n*j+1n)**2n),Q(1n,(3n*j+2n)**2n));
let sum=add(bracket(0n),bracket(1n)),sqrtLower=Q(173n,100n);
if(!gt(Q(3n),mul(sqrtLower,sqrtLower)))throw Error('sqrt bound');
if(sum.join()!==Q(309n,400n).join())throw Error('series bound');
let v3Lower=mul(mul(Q(3n,4n),sqrtLower),sum),cuspedLower=mul(Q(2n),v3Lower),weeksUpper2=mul(Q(2n),Q(943n,1000n));
if(!gt(v3Lower,Q(1n))||!gt(cuspedLower,weeksUpper2))throw Error('separator failed');
if(!gt(sub(Q(2n),weeksUpper2),Q(113n,1000n)))throw Error('gap');
console.log('PASS partial sum='+sum.join('/')+' v3>'+v3Lower.join('/')+' 2v3>'+cuspedLower.join('/')+' 2Weeks<'+weeksUpper2.join('/'));
