const m=5,tri=[],pairs=[],fours=[];for(let i=0;i<m;i++){fours.push([0,1,2,3,4].filter(j=>j!==i));for(let j=i+1;j<m;j++){pairs.push([i,j]);for(let k=j+1;k<m;k++)tri.push([i,j,k])}}
const pi=(i,j)=>pairs.findIndex(p=>p[0]===Math.min(i,j)&&p[1]===Math.max(i,j));const pm=(i,j)=>1<<pi(i,j),sm=S=>{let q=0;for(let i of S)for(let j of S)if(i<j)q|=pm(i,j);return q},triMs=tri.map(sm),fourMs=fours.map(sm);const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function rankok(mask){const Ts=tri.filter((_,i)=>mask>>i&1),Ms=Ts.map(T=>T.reduce((v,i)=>v|1<<i,0)),P=[];for(let i=0;i<Ts.length;i++)for(let j=i+1;j<Ts.length;j++){const a=Ts[i],b=Ts[j];if(a[0]===b[0]&&a[1]===b[1])P.push((1<<a[1])|(1<<a[2])|(1<<b[2]));if(a[1]===b[1]&&a[2]===b[2])P.push((1<<a[1])|(1<<a[0])|(1<<b[0]));}
let change=true;while(change){change=false;for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)if(pop(P[i]&P[j])>=2){P[i]|=P[j];P.splice(j,1);change=true;break}}
if(Ms.some(t=>P.some(p=>(p&t)===t)))return false;for(let p of P)for(let e=0;e<m;e++)if(!(p>>e&1)){
 const S=Ts.filter(t=>t.includes(e)&&t.filter(x=>x!==e).every(x=>p>>x&1)),anchors=[...new Set(S.filter(t=>t[1]!==e).map(t=>t[1]))];if(anchors.length>1)return false;if(anchors.length===1){const a=anchors[0];if(S.some(t=>t.includes(a)&&t[1]!==a))return false}
}return true}
const ok=Array.from({length:1024},(_,i)=>rankok(i)),patterns={};for(let d=2;d<=5;d++){const seen=new Map(),U=d+2;function gen(a){if(a.length===d){const p=[];for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)p.push(Math.sign(U-(a[j]-a[i])));seen.set(p.join(),a);return}for(let j=a.at(-1)+1;j<2*U;j++)gen([...a,j])}gen([0]);patterns[d]=[U,[...seen.values()]]}
let axis=0,panels=0,pmasks=0,coverage=0,surv=0,types={};
for(let code=0;code<5**5;code++){let x=code,a=[];for(let i=0;i<m;i++){a.push(x%5);x=Math.floor(x/5)}const d=new Set(a).size;if(d<2||Math.max(...a)!==d-1)continue;for(let s=0;s<16;s++){const sign=[1,...Array.from({length:4},(_,j)=>1-2*(s>>j&1))],det=(i,j)=>Math.sign(a[j]-a[i])*sign[i]*sign[j];if(pairs.some(([i,j])=>a[i]===a[j]&&sign[i]!==sign[j]))continue;axis++;
const Tp=tri.map(([i,j,k])=>{const D=[det(i,j),det(j,k),det(k,i)];return D.every(x=>x===1)||D.every(x=>x===-1)});
const [U,ps]=patterns[d];for(const p of ps){panels++;const dot=(i,j)=>Math.sign(U-Math.abs(p[a[j]]-p[a[i]]))*sign[i]*sign[j];let neg=0;for(const [i,j] of pairs)if(dot(i,j)<0)neg|=pm(i,j);const Tallow=tri.map((T,z)=>Tp[z]&&dot(T[0],T[1])<=0&&dot(T[1],T[2])<=0);
for(let f=neg;;f=(f-1)&neg){pmasks++;const req=1023^f,contacts=[];
for(let z=0;z<tri.length;z++)if(Tallow[z]){const T=tri[z],F=f&triMs[z],r=pop(F);if(r===2)continue;if(r===1){if(F===pm(T[0],T[2]))continue;const ep=pairs[31-Math.clz32(F)],i=T.find(q=>!ep.includes(q));if(ep.some(j=>dot(i,j)>=0))continue}
contacts.push([triMs[z],r===0?1<<z:0]);}
for(let z=0;z<5;z++){const S=fours[z],F=f&fourMs[z];if(pop(F)!==1)continue;if(F!==pm(S[1],S[2]))continue;if(a[S[0]]!==a[S[3]])continue;if(dot(S[0],S[1])>=0||dot(S[0],S[2])>=0||dot(S[3],S[1])>=0||dot(S[3],S[2])>=0)continue;
if(S.some(i=>!tri.some((T,q)=>Tp[q]&&T.includes(i)&&T.every(j=>S.includes(j)))))continue;
let tm=0;for(let q=0;q<10;q++)if(tri[q].every(i=>S.includes(i))&&!(f&triMs[q]))tm|=1<<q;
contacts.push([fourMs[z],tm]);}
const union=contacts.reduce((v,c)=>v|c[0],0);if((union&req)===req){coverage++;const memo=new Set();function dfs(rem,M){if(!ok[M])return false;if(!rem)return true;const key=(rem<<10)|M;if(memo.has(key))return false;memo.add(key);let choices=null;for(let i=0;i<10;i++)if(rem>>i&1){const C=contacts.filter(c=>(c[0]>>i&1)&&ok[M|c[1]]);if(!choices||C.length<choices.length)choices=C}for(const c of choices)if(dfs(rem&~c[0],M|c[1]))return true;return false}
if(dfs(req,0)){surv++;const key=f+':'+contacts.map(c=>c[0]).sort((a,b)=>a-b).join(',');types[key]=(types[key]||0)+1;}}
if(f===0)break;
}
}
}}
const expected={'76:19,176,896':10,'68:19,73,176,524,896':10};
if(axis!==4500||panels!==115740||pmasks!==4305060||coverage!==160||surv!==20||Object.keys(types).length!==2||Object.keys(expected).some(k=>types[k]!==expected[k]))throw Error(JSON.stringify({axis,panels,pmasks,coverage,surv,types}));
console.log('PASS',axis,panels,pmasks,coverage,surv,types);
