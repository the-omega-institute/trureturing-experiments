const m=5,tri=[],pairs=[],fours=[];for(let i=0;i<m;i++){fours.push([0,1,2,3,4].filter(j=>j!==i));for(let j=i+1;j<m;j++){pairs.push([i,j]);for(let k=j+1;k<m;k++)tri.push([i,j,k])}}
const pi=(i,j)=>pairs.findIndex(p=>p[0]===Math.min(i,j)&&p[1]===Math.max(i,j)),pm=(i,j)=>1<<pi(i,j),sm=S=>{let q=0;for(let i of S)for(let j of S)if(i<j)q|=pm(i,j);return q},tm=tri.map(sm),fm=fours.map(sm),pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function rankok(mask){const Ts=tri.filter((_,i)=>mask>>i&1),Ms=Ts.map(T=>T.reduce((v,i)=>v|1<<i,0)),P=[];for(let i=0;i<Ts.length;i++)for(let j=i+1;j<Ts.length;j++){const a=Ts[i],b=Ts[j];if(a[0]===b[0]&&a[1]===b[1])P.push((1<<a[1])|(1<<a[2])|(1<<b[2]));if(a[1]===b[1]&&a[2]===b[2])P.push((1<<a[1])|(1<<a[0])|(1<<b[0]));}
let change=true;while(change){change=false;for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)if(pop(P[i]&P[j])>=2){P[i]|=P[j];P.splice(j,1);change=true;break}}
if(Ms.some(t=>P.some(p=>(p&t)===t)))return false;for(let p of P)for(let e=0;e<m;e++)if(!(p>>e&1)){
 const S=Ts.filter(t=>t.includes(e)&&t.filter(x=>x!==e).every(x=>p>>x&1)),anchors=[...new Set(S.filter(t=>t[1]!==e).map(t=>t[1]))];if(anchors.length>1)return false;if(anchors.length===1){const a=anchors[0];if(S.some(t=>t.includes(a)&&t[1]!==a))return false}
}return true}
const ok=Array.from({length:1024},(_,i)=>rankok(i)),patterns={};for(let d=2;d<=5;d++){const seen=new Map(),U=d+2;function gen(a){if(a.length===d){const p=[];for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)p.push(Math.sign(U-(a[j]-a[i])));seen.set(p.join(),a);return}for(let j=a.at(-1)+1;j<2*U;j++)gen([...a,j])}gen([0]);patterns[d]=[U,[...seen.values()]]}
let axis=0,panels=0,coverage=0,surv=0,types={};
for(let code=0;code<5**5;code++){let x=code,a=[];for(let i=0;i<m;i++){a.push(x%5);x=Math.floor(x/5)}const d=new Set(a).size;if(d<2||Math.max(...a)!==d-1)continue;for(let s=0;s<16;s++){const sign=[1,...Array.from({length:4},(_,j)=>1-2*(s>>j&1))],det=(i,j)=>Math.sign(a[j]-a[i])*sign[i]*sign[j];if(pairs.some(([i,j])=>a[i]===a[j]&&sign[i]!==sign[j]))continue;axis++;
const Tp=tri.map(([i,j,k])=>{const D=[det(i,j),det(j,k),det(k,i)];return D.every(x=>x===1)||D.every(x=>x===-1)}),Fp=fours.map(S=>S.every(i=>tri.some((T,q)=>Tp[q]&&T.includes(i)&&T.every(j=>S.includes(j)))));
const [U,ps]=patterns[d];for(const p of ps){const dot=(i,j)=>Math.sign(U-Math.abs(p[a[j]]-p[a[i]]))*sign[i]*sign[j],Tallow=tri.map((T,z)=>Tp[z]&&dot(T[0],T[1])<=0&&dot(T[1],T[2])<=0),Fallow=fours.map((S,z)=>Fp[z]&&S.slice(0,-1).every((i,q)=>dot(i,S[q+1])<=0));if((Tallow.reduce((u,v,i)=>u|(v?tm[i]:0),0)|Fallow.reduce((u,v,i)=>u|(v?fm[i]:0),0))!==1023)continue;
for(let D=0;D<5;D++){panels++;const contacts=[];for(let z=0;z<10;z++)if(Tallow[z])contacts.push({s:tri[z],mask:tm[z],M:tri[z][1]===D?0:1<<z,imp:null});
for(let z=0;z<5;z++)if(Fallow[z]){const S=fours[z],i=S.indexOf(D);if(i!==1&&i!==2)continue;const L=S[i-1],R=S[i+1],other=[0,1,2,3,4].filter(j=>j!==D&&j!==L&&j!==R);if(a[other[0]]!==a[other[1]])continue;const d0=det(other[0],D);if(d0===0||det(other[0],L)!==-d0||det(other[0],R)!==-d0)continue;
let M=0;for(let q=0;q<10;q++)if(tri[q][1]!==D&&tri[q].every(j=>S.includes(j)))M|=1<<q;contacts.push({s:S,mask:fm[z],M,imp:[L,R]})}
if(contacts.reduce((v,c)=>v|c.mask,0)!==1023)continue;coverage++;
const memo=new Set();function compat(c1,c2){if(c1.imp&&(c2.s.includes(D)!==c1.imp.some(i=>c2.s.includes(i))))return false;if(c2.imp&&(c1.s.includes(D)!==c2.imp.some(i=>c1.s.includes(i))))return false;return true}
function dfs(rem,M,sel){if(!ok[M])return false;if(!rem)return true;const key=[rem,M,sel].join();if(memo.has(key))return false;memo.add(key);let choices=null;for(let i=0;i<10;i++)if(rem>>i&1){const C=contacts.map((c,j)=>[c,j]).filter(([c,j])=>(c.mask>>i&1)&&ok[M|c.M]&&contacts.every((q,l)=>!(sel>>l&1)||compat(c,q)));if(!choices||C.length<choices.length)choices=C}for(const [c,j] of choices)if(dfs(rem&~c.mask,M|c.M,sel|1<<j))return true;return false}
if(dfs(1023,0,0)){surv++;const key=D+':'+contacts.map(c=>c.s.join('')).join(',');types[key]=(types[key]||0)+1}
}
}
}}
const expected={'2:012,024,123,234,0234,0124':24,'1:012,014,034,123,234':60,'2:012,014,034,123,234':60,'3:012,014,034,123,234':60};if(axis!==4500||panels!==33010||coverage!==324||surv!==204||Object.keys(types).length!==4||Object.keys(expected).some(k=>types[k]!==expected[k]))throw Error(JSON.stringify({axis,panels,coverage,surv,types}));
console.log('PASS',axis,panels,coverage,surv,types);
