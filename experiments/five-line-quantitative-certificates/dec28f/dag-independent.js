// Independent mask fibre, signed polynomial, Parseval and shattering replay.
const pop=x=>{let a=0;while(x){x&=x-1;a++}return a},sg=x=>pop(x)%2?-1:1,sub=(a,b)=>(a&b)===a,assert=(b,m)=>{if(!b)throw Error(m)};
let families=0,fibers=0,evals=0,trace=0,shattered=0,nonSingletonShattered=0,maxByN={},properTV=0;
function test(n,M){const N=1<<n,I=N-1,p=n%2,d=1<<(n-1),F=new Map();families++;
 for(let Z=0;Z<N;Z++)if(pop(Z)%2===p){let U=0;for(const m of M)if(sub(m,Z))U|=m;const z=F.get(U)||[];z.push(Z);F.set(U,z)}
 let Uall=M.reduce((a,b)=>a|b,0),privateCounts=M.map((m,i)=>pop(m&~M.reduce((a,b,j)=>j===i?a:a|b,0)));let crit=Uall!==I?privateCounts.every(c=>c>=1):privateCounts.every(c=>c>=2);const actual=F.size===2**M.length;assert(actual===crit,"shatter");if(actual){shattered++;if(M.every(m=>pop(m)>=2)){nonSingletonShattered++;maxByN[n]=Math.max(maxByN[n]||0,M.length)}}
 const spectra=Array(d).fill(0);
 for(const [U,zs] of F){fibers++;let Uc=I^U;const E=M.filter(m=>!sub(m,U)).map(m=>m&Uc);const T=[];for(let t=Uc;;t=(t-1)&Uc){if(E.every(e=>!sub(e,t)))T.push(t);if(t===0)break}
 const zpred=T.filter(t=>(pop(U)+pop(t))%2===p).map(t=>U|t).sort((a,b)=>a-b);assert(zs.join(",")===zpred.join(","),"fiber");
 const countSum=T.length,alt=T.reduce((a,t)=>a+sg(t),0),par=(p+pop(U))%2?-1:1;assert(countSum+par*alt===2*zs.length,"count");
 let ss=0;for(let A=0;A<d;A++){let P1=T.reduce((a,t)=>a+sg(t&A),0),P2=T.reduce((a,t)=>a+sg(t&(I^A)),0),s=sg(A&U)*(P1+par*P2)/2,actualS=zs.reduce((a,Z)=>a+sg(A&Z),0);assert(s===actualS,"signed");let dS=zs.reduce((a,Z)=>a+sg(A&(I^Z)),0);assert(dS===sg(A)*s,"d sign");ss+=s*s;spectra[A]+=Math.abs(s);evals++}
 assert(ss===d*zs.length,"parseval");trace++;
 }
 for(let A=1;A<d;A++){let pos=0,neg=0,l1=0;for(const zs of F.values()){let a=0,b=0;for(const Z of zs)(sg(A&(I^Z))===1?a++:b++);pos+=a;neg+=b;l1+=Math.abs(a-b)}assert(pos===d/2&&neg===d/2&&l1===spectra[A],"TV");properTV++}
}
for(let n=1;n<=4;n++){let L=1<<n;for(let bits=0;bits<2**L;bits++){let M=[];for(let m=0;m<L;m++)if((bits>>m)&1)M.push(m);test(n,M)}}
let state=2815268;const rand=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state};
for(let n=5;n<=8;n++){let N=1<<n;for(let i=0;i<350;i++){const M=[];for(let m=0;m<N;m++)if((rand()>>>24)<(i%64))M.push(m);test(n,M)}
const star=Array.from({length:n-2},(_,i)=>1|(1<<(i+1)));test(n,star);const pairs=Array.from({length:Math.floor(n/2)},(_,i)=>(1<<(2*i))|(1<<(2*i+1)));if(n%2)pairs[0]|=1<<(n-1);test(n,pairs)}
console.log(JSON.stringify({families,fibers,evals,trace,shattered,nonSingletonShattered,maxByN,properTV}));
