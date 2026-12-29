const assert=(x,m)=>{if(!x)throw Error(m)}, trim=a=>{while(a.length>1&&a.at(-1)===0n)a.pop();return a}, val=(a,p)=>{if(!a)return Infinity;let v=0;while(a%p===0n){v++;a/=p}return v}, mod=(a,m)=>(a%m+m)%m;
const mul=(a,b,m)=>{let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=(c[i+j]+a[i]*b[j])%m;return trim(c.map(x=>mod(x,m)))};
const bin=(n)=>{let a=[1n];for(let i=1;i<=n;i++)a.push(a.at(-1)*BigInt(n-i+1)/BigInt(i));return a};
const plus=(a,b,m)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>mod((a[i]||0n)+(b[i]||0n),m)));
const rem=(a,b,m)=>{a=a.map(x=>mod(x,m));for(let i=a.length-1;i>=b.length-1;i--){let c=a[i];for(let j=0;j<b.length;j++)a[i-b.length+1+j]=mod(a[i-b.length+1+j]-c*b[j],m)}return trim(a.slice(0,b.length-1))};
const pow=(a,n,b,m)=>{let c=[1n];while(n){if(n&1)c=rem(mul(c,a,m),b,m);a=rem(mul(a,a,m),b,m);n>>=1}return c};
const inv=(x,p)=>{for(let a=1n;a<p;a++)if(mod(x*a,p)===1n)return a;throw Error("inverse")};
const prep=(f,p,w,b)=>{let P=Array(w+1).fill(0n);P[w]=1n;let U=trim(f.slice(w).map(x=>mod(x,p)));assert(U[0]!==0n,"unit");let d=p;
for(let j=1;j<b;j++){let m=d*p,prod=mul(P,U,m),L=Math.max(prod.length,f.length),E=Array.from({length:L},(_,i)=>{let e=mod((f[i]||0n)-(prod[i]||0n),m);assert(e%d===0n,"lift");return e/d});let A=[],u=inv(U[0],p);for(let i=0;i<w;i++){let e=E[i]||0n;for(let t=1;t<=i;t++)e-=A[i-t]*(U[t]||0n);A[i]=mod(u*e,p)}
let AU=mul(A,U,p),D=Array.from({length:Math.max(E.length,AU.length)},(_,i)=>mod((E[i]||0n)-(AU[i]||0n),p));assert(D.slice(0,w).every(x=>x===0n),"triangular");P=plus(P,A.map(x=>d*x),m);U=plus(U,D.slice(w).map(x=>d*x),m);d=m}
let E=plus(f,mul(P,U,d).map(x=>-x),d);assert(E.every(x=>!x),"factor");return P};
let panels=0,coeff=0,grade=0,sharp=0,precision=0;
for(let [p0,s,r,k] of [[3,1,1,2],[3,2,1,3],[3,2,1,4],[3,2,2,3],[3,3,1,4],[3,3,2,4],[7,1,1,2]]){let p=BigInt(p0),h=p0**s,w=(p0-1)*h,z=r+k-s,b=z+3,m=p**BigInt(b);let Q=Array(w+1).fill(0n);for(let j=0;j<p0;j++){let a=bin(j*h);for(let i=0;i<a.length;i++)Q[i]+=a[i]}for(let trial=0;trial<3;trial++){let P=Q.slice();for(let i=0;i<w;i++)P[i]=mod(P[i]+p**BigInt(r+1)*BigInt(i===0?trial+1===p0?1:trial+1:(i*7+trial*3)%p0),m);
let om=plus(pow([1n,1n],p0**k,P,m),[-1n],m),v=Math.min(...om.map((x,i)=>val(x,p)*w+i));assert(v===z*w+h,"exact grade");grade++;
let F=mul(P,[1n,2n],m),omega=bin(p0**k);omega[0]=0n;let g=plus(F,omega,m);let H=prep(g,p,w,b);for(let i=0;i<w;i++){let v=val(mod(H[i]-P[i],m),p);assert(v>=(i<h?z+1:z),"precision");coeff++;if(i===h){assert(v===z,"sharp");sharp++}}
let f2=plus(g,[p**BigInt(z+1)],m),H2=prep(f2,p,w,b);for(let i=0;i<w;i++){assert(val(mod(H2[i]-P[i],m),p)>=(i<h?z+1:z),"finite row precision");precision++}panels++}}
text({panels,coeff,grade,sharp,precision});
