const m=5,tri=[],pairs=[],fours=[];for(let i=0;i<m;i++){fours.push([0,1,2,3,4].filter(j=>j!==i));for(let j=i+1;j<m;j++){pairs.push([i,j]);for(let k=j+1;k<m;k++)tri.push([i,j,k])}}
const pm=(i,j)=>1<<pairs.findIndex(p=>p[0]===Math.min(i,j)&&p[1]===Math.max(i,j)),sm=S=>{let q=0;for(let i of S)for(let j of S)if(i<j)q|=pm(i,j);return q},tm=tri.map(sm),fm=fours.map(sm),vm=S=>S.reduce((x,i)=>x|1<<i,0),pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const patterns={};for(let d=2;d<=5;d++){const seen=new Map(),U=d+2;function gen(a){if(a.length===d){const p=[];for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)p.push(Math.sign(U-(a[j]-a[i])));seen.set(p.join(),a);return}for(let j=a.at(-1)+1;j<2*U;j++)gen([...a,j])}gen([0]);patterns[d]=[U,[...seen.values()]]}
let axis=0,panels=0,pmasks=0,surv=0,types={},bad=[];
for(let code=0;code<5**5;code++){let x=code,a=[];for(let i=0;i<m;i++){a.push(x%5);x=Math.floor(x/5)}const d=new Set(a).size;if(d<2||Math.max(...a)!==d-1)continue;for(let s=0;s<16;s++){const sign=[1,...Array.from({length:4},(_,j)=>1-2*(s>>j&1))],det=(i,j)=>Math.sign(a[j]-a[i])*sign[i]*sign[j];if(pairs.some(([i,j])=>a[i]===a[j]&&sign[i]!==sign[j]))continue;axis++;
const Tp=tri.map(([i,j,k])=>{const D=[det(i,j),det(j,k),det(k,i)];return D.every(x=>x===1)||D.every(x=>x===-1)});
const [U,ps]=patterns[d];for(const p of ps){panels++;const dot=(i,j)=>Math.sign(U-Math.abs(p[a[j]]-p[a[i]]))*sign[i]*sign[j];let neg=0;for(const [i,j] of pairs)if(dot(i,j)<0)neg|=pm(i,j);
const Ta=tri.map((T,z)=>Tp[z]&&dot(T[0],T[1])<=0&&dot(T[1],T[2])<=0);
for(let f=neg;;f=(f-1)&neg){pmasks++;const req=1023^f,base=[];
for(let z=0;z<tri.length;z++)if(Ta[z]){const T=tri[z],F=f&tm[z],r=pop(F);if(r===2)continue;if(r===1){if(F===pm(T[0],T[2]))continue;const ep=pairs[31-Math.clz32(F)],i=T.find(q=>!ep.includes(q));if(ep.some(j=>dot(i,j)>=0))continue}base.push({s:T,mask:tm[z]})}
if((base.reduce((v,c)=>v|c.mask,0)&req)===req){surv++;let names=base.map(c=>c.s.join('')),key=f+':'+names.join(',');types[key]=(types[key]||0)+1;
let cyc=names.every(x=>['012','014','034','123','234'].includes(x))&&['012','123','234'].every((x,i)=>names.includes(x)&&!(f&sm(x.split('').map(Number)))&&base.filter(c=>c.mask&pm(i,i+2)).length===1)&&['012','014','034','123','234'].every(x=>Tp[tri.findIndex(T=>T.join('')===x)]);
if(!cyc)throw Error(JSON.stringify({f,names,a,sign,p}));
}
if(f===0)break;}
}
}}
if(axis!==4500||panels!==115740||pmasks!==4305060||surv!==160||Object.keys(types).length!==7)throw Error(JSON.stringify({axis,panels,pmasks,surv,types}));console.log('PASS',axis,panels,pmasks,surv,Object.keys(types).length,JSON.stringify(types));
