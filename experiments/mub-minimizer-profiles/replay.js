// Exact modular reduction of cyclotomic odd-sector row minors.
const panels=[[3,4,1000003],[5,6,1000081],[7,8,1000133],[11,3,1000033],[13,3,1000039]];
function prime(n){for(let q=2;q*q<=n;q++)if(n%q===0)return false;return n>1}
function pow(a,e,Q){let b=1;while(e){if(e%2)b=b*a%Q;a=a*a%Q;e=Math.floor(e/2)}return b}
function det(A,Q){let d=1;A=A.map(r=>r.slice());for(let i=0;i<A.length;i++){let j=i;while(j<A.length&&A[j][i]===0)j++;if(j===A.length)return 0;if(j!==i){[A[i],A[j]]=[A[j],A[i]];d=(Q-d)%Q}let t=A[i][i];d=d*t%Q;let inv=pow(t,Q-2,Q);for(let k=i+1;k<A.length;k++){let c=A[k][i]*inv%Q;for(let l=i;l<A.length;l++)A[k][l]=(A[k][l]-c*A[i][l]%Q+Q)%Q}}return d}
let total=0;
for(const [p,m,Q] of panels){if(!prime(Q)||(Q-1)%p)throw Error("field");
let z=1,g=2;while(z===1)z=pow(g++,(Q-1)/p,Q);if(pow(z,p,Q)!==1||z===1)throw Error("root");
let h=(p-1)/2,R=Array.from({length:h},(_,i)=>Array.from({length:h},(_,j)=>+(i===j)));
let exp=e=>pow(z,((e%p)+p)%p,Q);
for(let a=0;a<m-1;a++)for(let b=1;b<=h;b++)R.push(Array.from({length:h},(_,i)=>{let x=i+1;return (exp(a*x*x+b*x)-exp(a*x*x-b*x)+Q)%Q}));
let n=0,rec=(prefix,start)=>{if(prefix.length===h){if(!det(prefix.map(i=>R[i]),Q))throw Error("singular");n++;return;}for(let i=start;i<=R.length-(h-prefix.length);i++)rec([...prefix,i],i+1)};rec([],0);total+=n;console.log(JSON.stringify({p,m,Q,z,minors:n}))
}
console.log(total);
