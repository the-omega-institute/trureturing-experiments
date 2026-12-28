// Independent exact polynomial-basis audit: cyclotomic roots and contact inversion.
const ck=x=>{if(!x)throw Error('failure')},bin=(n,k)=>{let b=1n;for(let j=1;j<=k;j++)b=b*BigInt(n-j+1)/BigInt(j);return b},vp=(x,p)=>{if(!x)return 100000;let v=0;while(x%p===0n){v++;x/=p}return v};
let C={profiles:0,rootPairs:0,uniformizers:0,productGrades:0,thresholdInversion:0,strongTrace:0};
for(let [p0,s] of [[3,0],[3,1],[3,2],[7,0],[7,1],[11,0]]){
 let p=BigInt(p0),h=p0**s,e=(p0-1)*h,k=s+1,M=p**20n,mod=x=>((x%M)+M)%M;
 let Q=Array(e+1).fill(0n);for(let a=0;a<p0;a++)for(let j=0;j<=a*h;j++)Q[j]+=bin(a*h,j);
 const vec=()=>Array(e).fill(0n),one=vec();one[0]=1n;let alpha=vec();alpha[1]=1n;
 const add=(a,b)=>a.map((x,i)=>mod(x+b[i])),sub=(a,b)=>a.map((x,i)=>mod(x-b[i])),scale=(a,b)=>a.map(x=>mod(x*b));
 function mul(a,b){let c=Array(2*e-1).fill(0n);for(let i=0;i<e;i++)for(let j=0;j<e;j++)c[i+j]=mod(c[i+j]+a[i]*b[j]);for(let j=c.length-1;j>=e;j--)for(let i=0;i<e;i++)c[j-e+i]=mod(c[j-e+i]-c[j]*Q[i]);return c.slice(0,e)}
 const grade=a=>Math.min(...a.map((x,i)=>e*vp(x,p)+i)),z=add(one,alpha),roots=[];let zp=one;
 for(let i=1;i<p0*h;i++){zp=mul(zp,z);if(i%p0)roots.push([i,sub(zp,one)])}
 for(let [a,x] of roots)for(let [b,y] of roots)if(a!==b){ck(grade(sub(x,y))===p0**vp(BigInt(a-b),p));C.rootPairs++}
 const F=t=>t+(p0-2)*h*Math.min(t,1)+Array.from({length:s},(_,i)=>(p0-1)*p0**(s-i-1)*Math.min(t,p0**(i+1))).reduce((x,y)=>x+y,0);
 const invScaled=m=>{for(let j=0;j<s;j++)if(m<=(j+2)*e)return p0**j*h+(m-(j+1)*e)*p0**j;return (m-((s+1)*e-h))*h};
 for(let m=e;m<=(s+2)*e+5;m++){let t=invScaled(m),value=t+(p0-2)*h*Math.min(t,h)+Array.from({length:s},(_,i)=>(p0-1)*p0**(s-i-1)*Math.min(t,h*p0**(i+1))).reduce((x,y)=>x+y,0);ck(value===m*h);C.thresholdInversion++}
 const ram=j=>j%(p0*h)===0?e:j%h===0?-h:0;
 const trace=a=>mod(a.reduce((z,x,i)=>z+x*Array.from({length:i+1},(_,j)=>BigInt((i-j)%2?-ram(j):ram(j))*bin(i,j)).reduce((x,y)=>x+y,0n),0n));
 let pow=alpha;
 for(let t=2;t<=h+5;t++){
  pow=mul(pow,alpha);if(Array.from({length:s+1},(_,j)=>p0**j).includes(t))continue;
  let beta=add(alpha,pow),gs=roots.map(([,x])=>grade(sub(beta,x))),m=gs.reduce((a,b)=>a+b,0);
  ck(Math.max(...gs)===t&&m===F(t));C.uniformizers++;
  let product=one;for(const [,x] of roots)product=mul(product,sub(beta,x));
  ck(grade(product)===m);C.productGrades++;
  if(t>h){let gam=add(one,beta),g=one;for(let j=1;j<=p0+2;j++){g=mul(g,gam);ck(vp(mod(trace(g)-BigInt(ram(j))),p)>=Math.floor(m/e)+vp(BigInt(j),p));C.strongTrace++;}}
 }C.profiles++;
}
console.log(C);
