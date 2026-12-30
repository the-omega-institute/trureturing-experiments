const p=23977n,q=23347n,s=14700n, M=p*p, A=[[0n,1n,0n],[0n,0n,1n],[1n,1n,1n]], I=[[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]], Ai=[[-1n,-1n,1n],[1n,0n,0n],[0n,1n,0n]];
const mod=(x,m)=>(x%m+m)%m;
function mul(A,B,m){return A.map((row,i)=>B[0].map((_,j)=>mod(row.reduce((x,a,k)=>x+a*B[k][j],0n),m)))}
function pow(A,n,m){let P=I;while(n){if(n&1n)P=mul(P,A,m);A=mul(A,A,m);n>>=1n;}return P;}
const eq=(A,B)=>A.every((row,i)=>row.every((x,j)=>x===B[i][j]));
const scalar=(s)=>I.map(row=>row.map(x=>x*s));
function T(n,m){let P=pow(n<0n?Ai:A,n<0n?-n:n,m);return mod(P[0][1]+P[0][2],m);}
function check(b,label){if(!b)throw Error(label);}
for(let d=2n;d*d<=p;d++)check(p%d!==0n,"prime");
check(q===37n*631n&&q%p!==0n,'q');
let C=pow(A,q,M);
check(eq(pow(A,q,p),scalar(s)),'scalar');
check(s!==1n&&mod(s*s*s,p)===1n,'scalar order');
check(!eq(pow(A,q/37n,p),scalar(pow(A,q/37n,p)[0][0])),'minimal37');
check(!eq(pow(A,q/631n,p),scalar(pow(A,q/631n,p)[0][0])),'minimal631');
const anchors=[0n,-17n,-4n,-1n],slopes=[11581n,11850n,8231n,9906n];
let a=0n,b=1n,c=1n,zeros=[];
for(let n=0n;n<q;n++){if(a===0n)zeros.push(n);[a,b,c]=[b,c,mod(a+b+c,p)];}
check(zeros.length===4&&zeros.every((z,i)=>z===mod(anchors[i],q)),'zero census');
for(let i=0;i<4;i++){let a=anchors[i];check(T(a,p**8n)===0n,'anchor');let z=T(a+q,M);check(z===p*slopes[i]&&slopes[i]!==0n,'slope');}
function v(n){let k=0;while(n!==0n&&n%p===0n){n/=p;k++;}return k}
let tests=0;
for(let a of anchors)for(let t of [1n,-1n,2n,-2n,17n,-17n,p,-p,p*p,-p*p,7n*p**3n,-7n*p**3n]){const k=1+v(t);let z=T(a+q*t,p**BigInt(k+1));check(z!==0n&&v(z)===k,'valuation controls');tests++;}
console.log(JSON.stringify({prime:String(p),period:String(q),matrix:C.map(r=>r.map(String)),scalarOrder:3,zeros:zeros.map(String),slopes:slopes.map(String),valuationControls:tests,status:"PASS"}));
