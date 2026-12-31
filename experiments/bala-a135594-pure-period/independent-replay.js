const result=(()=>{

function entringer(N){let row=[1n],E=[1n];for(let n=1;n<=N;n++){let next=[0n];for(let k=1;k<=n;k++)next.push(next[k-1]+row[n-k]);E.push(next[n]);row=next;}return E}
let E=entringer(166),a=[];for(let n=0;n<=83;n++){let c=1n,v=0n;for(let i=0;i<=n;i++){v+=(n-i)%2?-c*E[2*i]:c*E[2*i];c=c*BigInt(n-i)/BigInt(i+1);}let den=2n**BigInt(n);if(v%den)throw Error("not integral");a.push(v/den)}
if(a[21]!==4795850293421766287309338534240208820n)throw Error("bad a21");
let modechecks=0;const lam=i=>-((2n*BigInt(i)+1n)**2n+1n)/2n;function norm(x,q){return (x%q+q)%q}
function mpow(x,n,q){let y=1n;for(x=norm(x,q);n;n>>=1){if(n&1)y=y*x%q;x=x*x%q}return y}
for(let q=3;q<=199;q+=2)for(let n=0;n<a.length;n++){let M=BigInt(q),v=0n;for(let j=0;j<q;j++)v+=(j%2?-1n:1n)*mpow(lam(j),n,M);if(norm(v,M)!==norm(a[n],M))throw Error("mode "+q+","+n);modechecks++}
let pchecks=0,liftChecks=0;
for(let p=5;p<=1000;p+=4){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;let roots=Array.from({length:p},(_,j)=>j).filter(j=>(4*j*j+4*j+2)%p===0);if(roots.length!==2)throw Error("root count");let P=BigInt(p),Q=P*P,total=0n;for(let j of roots)for(let t=0;t<p;t++){let z=j+p*t;total+=(z%2?-1n:1n)*lam(z);liftChecks++}for(let j of roots){let x=BigInt(2*j+1-p),expected=(j%2?1n:-1n)*(x*x+1n);if(norm(total,Q)!==norm(expected,Q)||norm(total,Q)===0n)throw Error("nonunit");pchecks++}}
function add(a,b){let q=Array(Math.max(a.length,b.length)).fill(0n);for(let i=0;i<q.length;i++)q[i]=(a[i]||0n)+(b[i]||0n);return q}
function scale(a,s){return a.map(x=>x*s)}
function eq(a,b){return add(a,scale(b,-1n)).every(x=>x===0n)}
function T(a){let q=Array(a.length+1).fill(0n);for(let m=0;m<a.length;m++){let x=BigInt(m);if(m)q[m-1]+=x*(2n*x-1n)*a[m];q[m]+=2n*x*(2n*x+1n)*a[m];q[m+1]+=(x+1n)*(2n*x+1n)*a[m]}return q}
function U(a){let p=add(T(T(a)),scale(a,-1n));if(p.some(x=>x%2n))throw Error("nonintegral U");return p.map(x=>x/2n)}
for(let m=0;m<=90;m++){let a=Array(m+1).fill(0n);a[m]=1n;let b=Array(m%2?m:m+2).fill(0n);b[m%2?m-1:m+1]=1n;if(add(T(a),scale(b,-1n)).some(x=>x%2n))throw Error("swap");if(!eq(T(T(T(T(a)))),add(a,scale(add(U(a),U(U(a))),4n))))throw Error("operator identity")}
let u=U([0n,1n]),u2=U(u);if(u[0]!==3n||u2[0]!==342n)throw Error("half");
return {sourceTerms:a.length,modechecks,pchecks,liftChecks,operatorBasis:91,Uconstant:Number(u[0]),U2constant:Number(u2[0]),a21:a[21].toString()};

})();console.log(JSON.stringify(result));