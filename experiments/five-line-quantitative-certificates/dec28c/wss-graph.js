// Exact arithmetic replay: signed graph congruence counts and synchronized golden trace.
"use strict";
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const vp=(n,p)=>{let e=0;while(n%p===0&&n>0){e++;n/=p}return e};
function factors(m){let f=[];for(let p=2;p*p<=m;p++)if(m%p===0){const h=vp(m,p);f.push([p,h]);m/=p**h}if(m>1)f.push([m,1]);return f}
// edge [u,v,sign,divisor]
function comps(n,edges,q,t){let adj=Array.from({length:n},()=>[]);for(let [u,v,s,d] of edges)if(vp(d,q)>=t){adj[u].push([v,s]);adj[v].push([u,s])}
let seen=Array(n).fill(0),out=[];for(let u=0;u<n;u++)if(!seen[u]){let vs=[u],bal=true;seen[u]=1;for(let i=0;i<vs.length;i++){let v=vs[i];for(let [w,s] of adj[v])if(!seen[w]){seen[w]=s*seen[v];vs.push(w)}else if(seen[w]!==s*seen[v])bal=false}out.push({vs,bal})}return out}
function graphCount(n,M,edges){let ans=1n;for(let [p,h] of factors(M)){let exp=0;for(let t=1;t<=h;t++){let cs=comps(n,edges,p,t);
if(p!==2)exp+=cs.filter(c=>c.bal).length;else{let bad=new Set(comps(n,edges,p,t+1).filter(c=>!c.bal).flatMap(c=>c.vs));exp+=cs.filter(c=>!c.vs.some(v=>bad.has(v))).length}}
ans*=BigInt(p)**BigInt(exp)}return ans}
function brute(n,M,edges){let a=Array(n).fill(0),z=0n;function go(i){if(i===n){if(edges.every(([u,v,s,d])=>(a[u]-s*a[v])%d===0))z++;return}for(let k=0;k<M;k++){a[i]=k;go(i+1)}}go(0);return z}
const mul=([a,b],[c,d],m)=>[(a*c+b*d)%m,(a*d+b*c+b*d)%m];
function pow(g,k,m){let z=[1,0];while(k){if(k%2)z=mul(z,g,m);g=mul(g,g,m);k=Math.floor(k/2)}return z}
function fib(n,m){let a=0,b=1;for(let i=0;i<n;i++)[a,b]=[b,(a+b)%m];return a}
function chan(p,s,a){let m=p**s,g=pow([2,3],p**a,m),v=[1,0],trace=[];do{trace.push((2*v[0]+v[1])%m);v=mul(v,g,m);if(trace.length>3000)throw Error("period too long")}while(v[0]!==1||v[1]!==0);let M=trace.length,n=s-(p===5?1:0),D=[1];for(let j=1;j<=n;j++){let d=1;while(fib(2*p**a*d,p**j)!==0){d++;if(d>M)throw Error("threshold missing")}if(M%d)throw Error("bad divisor");D.push(d)}return{p,s,a,M,n,D,trace}}
function traceCount(n,channels){let M=channels.reduce((m,c)=>lcm(m,c.c.M),1);let edges=[],ans=0n;function go(i,sign){if(i===channels.length){ans+=BigInt(sign)*graphCount(n,M,edges);return}
let {u,v,c}=channels[i];for(let j=0;j<=c.n;j++){for(let e=0;e<=(j<c.n?1:0);e++){edges.push([u,v,1,c.D[j+e]],[u,v,-1,c.D[c.n-j]]);go(i+1,e?-sign:sign);edges.pop();edges.pop()}}}go(0,1);return [M,ans]}
function traceBrute(n,M,channels){let a=Array(n).fill(0),z=0n;function go(i){if(i===n){if(channels.every(({u,v,c})=>c.trace[a[u]%c.M]===c.trace[a[v]%c.M]))z++;return}for(let k=0;k<M;k++){a[i]=k;go(i+1)}}go(0);return z}
let seed=723579;function rng(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
let cnt=0,dyad=0,odd=0,mixed=0,assign=0;for(let M of [1,2,3,4,5,6,8,9,10,12,15,16,18,20])for(let n=1;n<=4;n++)for(let t=0;t<28;t++){let div=[];for(let d=1;d<=M;d++)if(M%d===0)div.push(d);let es=Array.from({length:rng(9)},()=>[rng(n),rng(n),rng(2)?1:-1,div[rng(div.length)]]);
let f=graphCount(n,M,es),b=brute(n,M,es);if(f!==b)throw Error(JSON.stringify({M,n,es,f:String(f),b:String(b)}));cnt++;assign+=M**n;if(M%2===0)dyad++;else odd++;if(M%2===0&&factors(M).length>1)mixed++}
let cs=[];for(let p of [2,3,5,7,11,13])for(let s=1;s<=3;s++)for(let a=0;a<=1;a++){let c=chan(p,s,a);if(c.M<=24)cs.push(c)}
let controls=0,actual=0,multi=0;for(let i=0;i<250;i++){let n=2+rng(3),E=Array.from({length:2+rng(3)},()=>({u:rng(n),v:rng(n),c:cs[rng(cs.length)]}));
let M=E.reduce((m,c)=>lcm(m,c.c.M),1);if(M**n>90000)continue;let [mm,f]=traceCount(n,E),b=traceBrute(n,M,E);if(mm!==M||f!==b)throw Error(JSON.stringify({n,M,E,f:String(f),b:String(b)}));controls++;actual+=M**n;if(new Set(E.map(x=>x.c.p)).size>1)multi++}
console.log(JSON.stringify({cnt,dyad,odd,mixed,assign,channels:cs.length,controls,actual,multi}));
