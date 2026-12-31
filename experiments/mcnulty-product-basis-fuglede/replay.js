"use strict";
// Coordinate data: Fan–Kadir, arXiv:2609.00087v1, Appendix A (public mathematical data).
const Ktxt="00000 02000 00001 10000 32020 01000 00100 21121 21220 02201 00010 30010 10030 22030 00300 21321";
const Etxt="00000 00120 02210 22310 02031 22131 20201 20321 11330 23030 23110 31230 03231 03311 11111 31011";
const T0txt="00000 20020 23011 03031 13010 33030 13200 33220 03000 23020 00210 20230 10231 30211 00230 20210 33231 13211 23210 03230 00020 20000 03020 23000 10030 30010 10220 30200 33021 13001 30220 10200";
const T1txt="00000 31000 03010 12231 13221 02100 02300 10131 10331 02001 21231 10230 31211 11231 13010 33030 23201 03221 01000 21020 12131 12230 12331 30030 12030 10010 02221 22201 00001 20021 00020 20000";
const assert=(p,m)=>{if(!p)throw Error(m)};
const mod=[4,4,4,4,2,2],N=1024,HN=512;
const enc=v=>{let n=0,p=1;for(let i=0;i<v.length;i++){n+=p*v[i];p*=mod[i]}return n};
const dec=(n,d=5)=>{let v=[];for(let i=0;i<d;i++){v.push(n%mod[i]);n=Math.floor(n/mod[i])}return v};
const parse=s=>s.trim().split(/\s+/).map(t=>enc([...t].map(Number)));
const K=parse(Ktxt),E=parse(Etxt),T0=parse(T0txt),T1=parse(T1txt);
const A=[...T0,...T1.map(x=>x+HN)],B=E.slice();
const add=(a,b,d=5)=>enc(dec(a,d).map((x,i)=>(x+dec(b,d)[i])%mod[i]));
const neg=(a,d=5)=>enc(dec(a,d).map((x,i)=>(mod[i]-x)%mod[i]));
const diff=(a,b,d=5)=>add(a,neg(b,d),d);
const inner=(a,b,d=5)=>dec(a,d).reduce((s,x,i)=>(s+(i>=4?2:1)*x*dec(b,d)[i])%4,0);
function ft(S,k,d=5){let cnt=[0,0,0,0];for(const a of S)cnt[inner(a,k,d)]++;return[cnt[0]-cnt[2],cnt[1]-cnt[3]]}
const norm=([x,y])=>x*x+y*y,zero=([x,y])=>x===0&&y===0;
function tile(X,Y,n,d){let c=Array(n).fill(0);for(const x of X)for(const y of Y)c[add(x,y,d)]++;return c.every(z=>z===1)}
assert([K,E,T0,T1].every((S,i)=>new Set(S).size===S.length&&S.length===(i<2?16:32)),"source sets");
let gramChecks=0;for(const x of E)for(const y of E){assert(norm(ft(K,diff(x,y)))===(x===y?256:0),"E spectrum K");gramChecks++}
assert(tile(E,T0,HN,5)&&tile(E,T1,HN,5),"two tilings");
assert(tile(A,B,N,6),"literal product tiling");
// Independently exhaust exact covers of H by K-translates, with first translate zero by symmetry.
const shifts=Array.from({length:HN},(_,t)=>K.map(k=>add(k,t)));
const masks=shifts.map(v=>v.reduce((m,x)=>m|(1n<<BigInt(x)),0n));
const cover=Array.from({length:HN},()=>[]);
shifts.forEach((v,i)=>v.forEach(k=>cover[k].push(i)));
const full=(1n<<BigInt(HN))-1n;
let nodes=0,leaves=0;
function notTile(occ){nodes++;if(occ===full)return false;
let best=null;for(let j=0;j<HN;j++){if(occ&(1n<<BigInt(j)))continue;
let c=cover[j].filter(t=>(masks[t]&occ)===0n);
if(c.length===0){leaves++;return true}
if(best===null||c.length<best.length)best=c;
}
for(const t of best)if(!notTile(occ|masks[t]))return false;
return true
}
assert(notTile(masks[0]),"K cannot tile H");
const D=new Set();for(const k of K)for(const l of K)if(k!==l)D.add(diff(k,l));
for(const d of D)assert(norm(ft(T0,d))!==norm(ft(T1,d)),"magnitude separation");
// At horizontal d, the Gamma Fourier coefficient cannot cancel.
for(const d of D)assert(!zero(ft(A,d,6)),"Gamma forbidden frequency");
const fA=Array.from({length:N},(_,d)=>ft(A,d,6)),fB=Array.from({length:N},(_,d)=>ft(B,d,6));
let pairChecks=0;for(let x=0;x<N;x++)for(let y=x+1;y<N;y++){let d=diff(x,y,6);assert(zero(fA[d])||zero(fB[d]),"actual product-vector inner product zero");pairChecks++}
console.log(JSON.stringify({ambient:N,factorDimensions:[A.length,B.length],gramChecks,exactCoverNodes:nodes,deadLeaves:leaves,forbiddenDifferences:D.size,pairChecks,status:"PASS"}));
