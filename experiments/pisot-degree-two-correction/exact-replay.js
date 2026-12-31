// Integer-exact independent audit of the seed y=sqrt(2)-1 at beta=2+sqrt(2).
// Pairs [a,b] represent a+b sqrt(2). No floating-point arithmetic except bit length.
const mul=([a,b],[c,d])=>[a*c+2n*b*d,a*d+b*c];
function pow(x,k){let r=[1n,0n];while(k){if(k&1)r=mul(r,x);x=mul(x,x);k>>=1}return r}
function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function fl([a,b]){
 if(b===0n)return a;
 let r=isqrt(2n*b*b);
 // 2b^2 is not a square for b!=0, hence negative sign requires ceiling.
 if(r*r>=2n*b*b||(r+1n)*(r+1n)<=2n*b*b)throw Error("integer sqrt bound");
 return a+(b>0n?r:-r-1n);
}
function order(a,p){let x=1;for(let i=1;i<p;i++){x=x*a%p;if(x===1)return i}throw Error("order")}
let out=[];
for(let p of [3,5,11,13,19,29]){
 let n=p+1,B=pow([2n,1n],n),x=[-1n,1n],seen=new Map(),s=0;
 while(s<1000000){
  let key=x.toString();
  if(seen.has(key)){
   let pre=seen.get(key),t=s-pre,o=order(2,p);
   if(t%o)throw Error("invalid order");
   out.push({p,n,pre,t,o,B:B.map(String)});
   break;
  }
  seen.set(key,s);x=mul(B,x);let f=fl(x);x[0]-=f;s++;
 }
 if(s===1000000)out.push({p,n,lower:s});
}
console.log(JSON.stringify(out));
// Exact expected (n,pre,period): (4,2,2),(6,2,4),(12,2,10),
// (14,2,2652),(20,2,3654),(30,2,58156).
