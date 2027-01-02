const ck=(x,m)=>{if(!x)throw Error(m||"assert")},mod=(a,m)=>(a%m+m)%m,pow=k=>2n**BigInt(k),vp=x=>{if(x===0n)return Infinity;let n=0;while(x%2n===0n){x/=2n;n++}return n};
function inv(a,m){a=mod(a,m);let x=1n,y=0n,b=m;while(b){const q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}ck(a===1n);return mod(x,m)}
let crit=0,regular=0,values=0,roots=0,skipped=0;
for(let P of [-16,-6,-4,-2,-1,1,2,3,4,6,8,10,16,32].map(BigInt))for(let X=-1n;X<=3n;X++)for(let Y=-1n;Y<=3n;Y++){if(X%2n===0n&&Y%2n===0n)continue;let odd=Boolean(P%2n),a=odd?0n:P/2n,q=odd?1n:2n,D=(P*P+4n)/(q*q),m=odd?6:a%2n?4:2,s=odd||a%2n?1:vp(a),K0=(2n*Y-P*X)/q,t=odd?2:((a%2n&&K0%2n===0n)?s+2:s+1),C=X,B=Y,H=D*pow(2*s);
for(let r=0;r<m;r++){let K=(2n*B-P*C)/q,M=pow(s+1)*K,L=D*C*pow(s+1);let critical=C!==0n&&vp(K)>=vp(L);
if(critical){let A=vp(H)+vp(C)+1,k=Math.max(A+3,t+5);if(k>12){skipped++;}else{let z=K/L;ck(z*L===K||vp(K)>=vp(L)); // integral 2-adic quotient may not be rational integer
let modulus=pow(k),zmod=mod(K/pow(vp(L))*inv(L/pow(vp(L)),modulus),modulus),y=0n;
for(let j=1;j<=k;j++){let Mj=pow(j);if(mod(y+zmod*(1n+H*y*y),Mj)!==0n)y+=pow(j-1);ck(mod(y+zmod*(1n+H*y*y),Mj)===0n);roots++}
let f=(y)=>mod((C*(1n+H*y*y)+M*y)*inv(1n-H*y*y,modulus),modulus),target=f(y),n=0;for(let q0=0n;q0<pow(k-t);q0++){if(f(q0)===target)n++;values++}ck(n===Number(pow(k-t-Math.ceil((k-A)/2))),"critical");crit++;}}
else{let w=s+1+vp(K),k=Math.max(w+3,t+2);if(k>12)skipped++;else{let modulus=pow(k),f=y=>mod((C*(1n+H*y*y)+M*y)*inv(1n-H*y*y,modulus),modulus),ball=pow(w+1),centers=[f(0n),f(1n)],counts=new Map();for(let y=0n;y<pow(k-t);y++){let c=f(y);ck(mod(c-centers[Number(y%2n)],ball)===0n);counts.set(c,(counts.get(c)||0)+1);values++}for(let b=0n;b<modulus;b++){let pred=centers.filter(c=>mod(b-c,ball)===0n).length*Number(pow(w-t));ck((counts.get(b)||0)===pred,"uniform")}regular++;}}
[C,B]=[B,P*B+C]}}
ck(crit&&regular);console.log("PASS",crit,"critical center branches",regular,"regular uniform parity branches",roots,"critical lift bits",values,"actual Cayley slots",skipped,"depth-cap branches not sampled")
