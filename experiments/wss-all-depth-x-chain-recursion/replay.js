const ok=x=>{if(!x)throw Error("assert")}; let panels=0,carry=0,actions=0,depth=0,shallow=0,d4=0;
function mod(x,p){return ((x%p)+p)%p}
function red(a,F,p,d){a=Array.from({length:d},(_,i)=>BigInt(a[i]||0));for(let i=0;i<d;i++){const r=mod(a[i],p), q=(a[i]-r)/p;a[i]=r;for(let j=2;j+i<d;j++)a[i+j]+=q*BigInt(F[j]||0)}return a}
function poly(m,d){let c=1n;const r=[0n];for(let i=1;i<d;i++){c=c*(m-BigInt(i)+1n)/BigInt(i);r.push(c)}return r}
const zero=a=>a.every(x=>x===0n),eq=(a,b)=>a.every((x,i)=>x===b[i]);
for(const p0 of [3,7,11])for(let d=3;d<=(p0===3?8:p0===7?6:5);d++)for(let v=1;v<=3;v++){
const p=BigInt(p0),m=p**BigInt(v),n=p0**(d-3);let count=0;
for(let k=0;k<n;k++){
const F=Array(d).fill(0);let z=k;for(let j=2;j<d-1;j++){F[j]=z%p0;z=Math.floor(z/p0)}
const target=red(poly(m,d),F,p,d),pass=zero(target);panels++;if(pass)count++;
for(let top=0;top<p0;top++){F[d-1]=top;ok(eq(target,red(poly(m,d),F,p,d)));carry++;} F[d-1]=0;
if(pass){for(let b=0;b<d;b++){const shifted=Array(d).fill(0n);poly(m,d).forEach((x,j)=>{if(j+b<d)shifted[j+b]=x});ok(zero(red(shifted,F,p,d)));actions++}
for(let dd=3;dd<d;dd++){ok(zero(red(poly(m,dd),F.slice(0,dd),p,dd)));depth++;}}
if(m<=343n&&k<5){let a=Array(d).fill(0n);a[0]=1n;for(let i=0n;i<m;i++)a=red(a.map((x,j)=>x+(a[j-1]||0n)),F,p,d);a[0]-=1n;ok(eq(red(a,F,p,d),target));actions++;}
}
if(d<=2*v+1){ok(count===n);shallow++}
if(d===4){ok(count===(v===1?1:p0));d4++}
console.log({p:p0,d,v,count});
}
console.log({panels,carry,actions,depth,shallow,d4});
