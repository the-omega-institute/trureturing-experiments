// Literal binary/heterogeneous-alphabet signed trades. Integer signatures only.
const shapes=[[2],[3],[2,2],[3,2],[3,3],[2,2,2],[3,2,2],[3,3,2],[2,2,2,2],[3,2,2,2],[3,2,2,3],[2,2,2,2,2]];
function combinations(n,k,cb,a=[],i=0){if(k===0){cb(a);return}for(let j=i;j<=n-k;j++){a.push(j);combinations(n,k-1,cb,a,j+1);a.pop()}}
function bits(n){let c=0;while(n){c+=n&1;n>>=1}return c}
let cases=0,signatures=0,pairs=0,faces=0,smallerSameSignaturePairs=0;
for(const ns of shapes){
 const n=ns.length,N=ns.reduce((a,b)=>a*b,1),X=Array.from({length:N},(_,k)=>{let z=k;return ns.map(q=>{let a=z%q;z=Math.floor(z/q);return a})});
 const maps=Array.from({length:1<<n},(_,F)=>X.map(x=>{let a=0,q=1;for(let i=0;i<n;i++)if(F>>i&1){a+=x[i]*q;q*=ns[i]}return a}));
 function sig(s,Fs){return Fs.map(F=>s.map(i=>maps[F][i]).sort((a,b)=>a-b).join(",")).join("|")}
 function disjoint(a,b){return a.every(i=>!b.includes(i))}
 for(let m=1;m<=n;m++){
  const h=2**(m-1);if(h>N/2||((N>24)&&h>4)||((N>16)&&h>8))continue;
  const low=Array.from({length:1<<n},(_,F)=>F).filter(F=>bits(F)===m-1);
  const groups=new Map();
  combinations(N,h,s=>{
   const key=sig(s,low),prev=groups.get(key)??[];
   for(const b of prev){
    if(!disjoint(s,b))continue;
    pairs++;const u=s.concat(b),sg=new Map([...s.map(i=>[i,1]),...b.map(i=>[i,-1])]);
    let pivot=-1;for(let F=0;F<(1<<n);F++)if(bits(F)===m&&sig(s,[F])!==sig(b,[F])){pivot=F;break}
    if(pivot<0)throw Error("no pivot");
    const coords=Array.from({length:n},(_,i)=>i).filter(i=>(pivot>>i)&1),vals=coords.map(i=>[...new Set(u.map(k=>X[k][i]))]);
    if(vals.some(v=>v.length!==2))throw Error("not binary");
    const t=k=>coords.map((i,j)=>vals[j].indexOf(X[k][i]));
    let label0;for(const k of u){const a=sg.get(k)*(-1)**t(k).reduce((a,b)=>a+b,0);if(label0===undefined)label0=a;else if(a!==label0)throw Error("not parity");}
    const B=coords.map(()=>0);
    for(let i=0;i<n;i++){
     if(new Set(u.map(k=>X[k][i])).size===1)continue;
     const choices=coords.map((_,j)=>j).filter(j=>[0,1].every(a=>new Set(u.filter(k=>t(k)[j]===a).map(k=>X[k][i])).size===1));
     if(choices.length!==1)throw Error("nonfactor");B[choices[0]]|=1<<i;
    }
    if(B.some(x=>x===0))throw Error("empty block");
    for(let F=0;F<(1<<n);F++){faces++;if((sig(s,[F])===sig(b,[F]))!==B.some(Bj=>!(F&Bj)))throw Error("zero face criterion")}
   }
   prev.push(s.slice());groups.set(key,prev);signatures++;
  });
  if(h>1){const groups2=new Map();for(let k=1;k<h;k++){if(k>4||N>30&&k>3)break;groups2.clear();combinations(N,k,s=>{const key=sig(s,low),p=groups2.get(key)??[];for(const b of p){smallerSameSignaturePairs++;if(disjoint(s,b))throw Error("too small")}p.push(s.slice());groups2.set(key,p)})}}
  cases++;
 }
}
if(cases!==31||signatures!==861273||pairs!==4271||faces!==87896)throw Error("unexpected coverage count");
console.log(JSON.stringify({cases,signatures,pairs,faces,smallerSameSignaturePairs}));
