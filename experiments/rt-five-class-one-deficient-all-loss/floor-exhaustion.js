const m=5,tri=[],pairs=[],fours=[];for(let i=0;i<m;i++){fours.push([0,1,2,3,4].filter(j=>j!==i));for(let j=i+1;j<m;j++){pairs.push([i,j]);for(let k=j+1;k<m;k++)tri.push([i,j,k])}}
const pm=(i,j)=>1<<pairs.findIndex(p=>p[0]===Math.min(i,j)&&p[1]===Math.max(i,j)),sm=S=>{let q=0;for(let i of S)for(let j of S)if(i<j)q|=pm(i,j);return q},tm=tri.map(sm),fm=fours.map(sm),vm=S=>S.reduce((x,i)=>x|1<<i,0),pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function rankok(mask){const Ts=tri.filter((_,i)=>mask>>i&1),Ms=Ts.map(vm),P=[];for(let i=0;i<Ts.length;i++)for(let j=i+1;j<Ts.length;j++){const a=Ts[i],b=Ts[j];if(a[0]===b[0]&&a[1]===b[1])P.push(vm([a[1],a[2],b[2]]));if(a[1]===b[1]&&a[2]===b[2])P.push(vm([a[1],a[0],b[0]]));}
let change=true;while(change){change=false;for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)if(pop(P[i]&P[j])>=2){P[i]|=P[j];P.splice(j,1);change=true;break}}
if(Ms.some(t=>P.some(p=>(p&t)===t)))return false;for(let p of P)for(let e=0;e<m;e++)if(!(p>>e&1)){const S=Ts.filter(t=>t.includes(e)&&t.filter(x=>x!==e).every(x=>p>>x&1)),anchors=[...new Set(S.filter(t=>t[1]!==e).map(t=>t[1]))];if(anchors.length>1)return false;if(anchors.length===1){const a=anchors[0];if(S.some(t=>t.includes(a)&&t[1]!==a))return false}}return true}
const ok=Array.from({length:1024},(_,i)=>rankok(i)),patterns={};for(let d=2;d<=5;d++){const seen=new Map(),U=d+2;function gen(a){if(a.length===d){const p=[];for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)p.push(Math.sign(U-(a[j]-a[i])));seen.set(p.join(),a);return}for(let j=a.at(-1)+1;j<2*U;j++)gen([...a,j])}gen([0]);patterns[d]=[U,[...seen.values()]]}
let axis=0,panels=0,pmasks=0,coverage=0,surv=0,types={},byFloor={},cyclic=0,dup0=0,dup32=0;
for(let code=0;code<5**5;code++){let x=code,a=[];for(let i=0;i<m;i++){a.push(x%5);x=Math.floor(x/5)}const d=new Set(a).size;if(d<2||Math.max(...a)!==d-1)continue;for(let s=0;s<16;s++){const sign=[1,...Array.from({length:4},(_,j)=>1-2*(s>>j&1))],det=(i,j)=>Math.sign(a[j]-a[i])*sign[i]*sign[j];if(pairs.some(([i,j])=>a[i]===a[j]&&sign[i]!==sign[j]))continue;axis++;
const Tp=tri.map(([i,j,k])=>{const D=[det(i,j),det(j,k),det(k,i)];return D.every(x=>x===1)||D.every(x=>x===-1)}),Fp=fours.map(S=>S.every(i=>tri.some((T,q)=>Tp[q]&&T.includes(i)&&T.every(j=>S.includes(j)))));
const [U,ps]=patterns[d];for(const p of ps){panels++;const dot=(i,j)=>Math.sign(U-Math.abs(p[a[j]]-p[a[i]]))*sign[i]*sign[j];let neg=0;for(const [i,j] of pairs)if(dot(i,j)<0)neg|=pm(i,j);
const Ta=tri.map((T,z)=>Tp[z]&&dot(T[0],T[1])<=0&&dot(T[1],T[2])<=0),Fa=fours.map((S,z)=>Fp[z]&&S.slice(0,-1).every((i,q)=>dot(i,S[q+1])<=0)),possible4=fours.map((S,z)=>{if(!Fa[z])return null;const floor=a[S[0]]===a[S[3]]&&dot(S[0],S[1])<0&&dot(S[0],S[2])<0&&dot(S[3],S[1])<0&&dot(S[3],S[2])<0,Ds=[];for(const i of [1,2]){const D=S[i],L=S[i-1],R=S[i+1],oth=[0,1,2,3,4].filter(j=>j!==D&&j!==L&&j!==R),sg=det(oth[0],D);if(a[oth[0]]===a[oth[1]]&&sg!==0&&det(oth[0],L)===-sg&&det(oth[0],R)===-sg)Ds.push([D,L,R])}return {floor,Ds}});
for(let f=neg;;f=(f-1)&neg){pmasks++;const req=1023^f,base=[],strict4=[];
for(let z=0;z<tri.length;z++)if(Ta[z]){const T=tri[z],F=f&tm[z],r=pop(F);if(r===2)continue;if(r===1){if(F===pm(T[0],T[2]))continue;const ep=pairs[31-Math.clz32(F)],i=T.find(q=>!ep.includes(q));if(ep.some(j=>dot(i,j)>=0))continue}base.push({s:T,mask:tm[z],M:r===0?1<<z:0,imp:null})}
for(let z=0;z<5;z++){const info=possible4[z];if(!info)continue;const S=fours[z],F=f&fm[z];let M=0;for(let q=0;q<10;q++)if(tri[q].every(i=>S.includes(i))&&!(f&tm[q]))M|=1<<q;
if(F===0){for(const [D,L,R] of info.Ds)strict4.push({D,s:S,mask:fm[z],M,imp:[L,R]})}
else if(info.floor&&F===pm(S[1],S[2]))base.push({s:S,mask:fm[z],M,imp:null});
}
if(((base.reduce((v,c)=>v|c.mask,0)|strict4.reduce((v,c)=>v|c.mask,0))&req)===req){
for(let D=0;D<5;D++){let fullmask=1023;for(let q=0;q<10;q++)if(tri[q][1]===D)fullmask&=~(1<<q);const contacts=base.concat(strict4.filter(c=>c.D===D)).map(c=>({...c,M:c.M&fullmask}));if((contacts.reduce((v,c)=>v|c.mask,0)&req)!==req)continue;coverage++;
const memo=new Set();function compat(c1,c2){if(c1.imp&&(c2.s.includes(D)!==c1.imp.some(i=>c2.s.includes(i))))return false;if(c2.imp&&(c1.s.includes(D)!==c2.imp.some(i=>c1.s.includes(i))))return false;return true}
function dfs(rem,M,sel){if(!ok[M])return false;if(!rem)return true;const key=[rem,M,sel].join();if(memo.has(key))return false;memo.add(key);let choices=null;for(let i=0;i<10;i++)if(rem>>i&1){const C=contacts.map((c,j)=>[c,j]).filter(([c,j])=>(c.mask>>i&1)&&ok[M|c.M]&&contacts.every((q,l)=>!(sel>>l&1)||compat(c,q)));if(!choices||C.length<choices.length)choices=C}for(const [c,j] of choices)if(dfs(rem&~c.mask,M|c.M,sel|1<<j))return true;return false}
if(dfs(req,0,0)){surv++;const names=contacts.map(c=>c.s.join('')),key=D+':'+f+':'+names.join(',');types[key]=(types[key]||0)+1;byFloor[pop(f)]=(byFloor[pop(f)]||0)+1;
 if(D===2&&f===0&&names.join()==='012,024,123,234,0234,0124')dup0++;
 else if(D===2&&f===32&&names.join()==='012,024,234,0234,0124')dup32++;
 else {if(![0,4,64,68,76].includes(f)||!names.every(x=>['012','014','034','123','234'].includes(x)))throw Error('new type '+key);
 for(const [name,edge] of [['012',pm(0,2)],['123',pm(1,3)],['234',pm(2,4)]]){if(f&edge)throw Error('mandatory floor');const cov=contacts.filter(c=>c.mask&edge);if(cov.length!==1||cov[0].s.join('')!==name||(cov[0].mask&f))throw Error('mandate '+key);}
 for(let R of ['012','014','034','123','234'])if(!Tp[tri.findIndex(T=>T.join('')===R)])throw Error('cyclic sign missing '+key+' '+R); cyclic++;
 }
 }
}}
if(f===0)break;}
}
}}
if(axis!==4500||panels!==115740||pmasks!==4305060||coverage!==842||surv!==562||Object.keys(types).length!==27||cyclic!==520||dup0!==24||dup32!==18)throw Error(JSON.stringify({axis,panels,pmasks,coverage,surv,types,cyclic,dup0,dup32}));
console.log('PASS',axis,panels,pmasks,coverage,surv,Object.keys(types).length,cyclic,dup0,dup32);
