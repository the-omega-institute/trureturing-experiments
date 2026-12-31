// Spiro 2019 Q6.5, finite controls; proof is separate.
const assert=(z)=>{if(!z)throw Error("assert")};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const coeff=(t,P)=>P===0?[(3n**BigInt(t)-(-2n)**BigInt(t))/5n,6n*(3n**BigInt(t-1)-(-2n)**BigInt(t-1))/5n]:[(3n**BigInt(t)-(-1n)**BigInt(t))/4n,3n*(3n**BigInt(t-1)-(-1n)**BigInt(t-1))/4n];
const abs=a=>a<0n?-a:a;
const mod=(a,m)=>(a%m+m)%m;
let formula=0,small=0,panels=0,pairs=0,band=0;
for(let P=0;P<2;P++){let a=1n,b=BigInt(P===0?1:2);for(let t=2;t<=100;t++){let [u,v]=coeff(t,P);assert(u===b&&v===BigInt(P===0?6:3)*a&&gcd(u,v)===1n);[a,b]=[b,BigInt(P===0?1:2)*b+BigInt(P===0?6:3)*a];formula++}}
for(let t=3;t<=10;t++){
const M=3n**BigInt(t),X=M*M/1000n;
if(X===0n)continue;
let sets=[new Set(),new Set()],now=[new Set(),new Set()],higher=[new Set(),new Set()];
for(let P=0;P<2;P++){
 for(let s=t;s<=2*t+2;s++){const [u,v]=coeff(s,P);if(u+v>X)break;
 for(let a=1n;u*a+v<=X;a++)for(let b=1n;u*a+v*b<=X;b++){
 const n=u*a+v*b;assert(n>0n&&n<=X);sets[P].add(n);pairs++;
 if(s===t){assert(!now[P].has(n));now[P].add(n)}else higher[P].add(n);
 if(P===1){const q=mod(4n*n,M);assert((q<M-q?q:M-q)<=24n*X/M+1n);band++}
 }
 }
}
let e0=0,e1=0,both=0;
for(const n of now[0]){if(!sets[1].has(n))e0++;else both++}
for(const n of now[1]){if(!sets[0].has(n))e1++}
assert(e0+both===now[0].size);
panels++;
console.log("t",t,"X",String(X),"now",now.map(z=>z.size),"tail",higher.map(z=>z.size),"exclusive certified",e0,e1);
}
for(let n=1;n<=500;n++){
let max=[2,2];
for(let P=0;P<2;P++)for(let t=2;t<=20;t++){let [u,v]=coeff(t,P);if(u+v>BigInt(n))break;
for(let a=1n;u*a+v<=BigInt(n);a++)if((BigInt(n)-u*a)%v===0n){max[P]=t+1;break}}
for(let P=0;P<2;P++){let best=2;for(let a=1;a<=n;a++)for(let b=1;b<=n;b++){let x=b,y=a,j=2;while(y<n){[x,y]=[y,(P===0?1:2)*y+(P===0?6:3)*x];j++}if(y===n)best=Math.max(best,j)}assert(best===max[P]);small++}
if(n>=100)break; // independent literal seed walk controls up to 100
}
console.log(JSON.stringify({formula,small,panels,pairs,band}));
