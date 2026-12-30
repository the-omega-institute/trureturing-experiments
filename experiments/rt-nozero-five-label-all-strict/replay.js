const m=5,tri=[];for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)for(let c=b+1;c<m;c++)tri.push([a,b,c]);
const masks=tri.map(T=>T.reduce((v,i)=>v|1<<i,0)),pairs=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)pairs.push([i,j]);
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function rankok(mask){
 const Ts=tri.filter((_,i)=>mask>>i&1),Ms=masks.filter((_,i)=>mask>>i&1),P=[];
 for(let i=0;i<Ts.length;i++)for(let j=i+1;j<Ts.length;j++){const a=Ts[i],b=Ts[j];if(a[0]===b[0]&&a[1]===b[1])P.push((1<<a[1])|(1<<a[2])|(1<<b[2]));if(a[1]===b[1]&&a[2]===b[2])P.push((1<<a[1])|(1<<a[0])|(1<<b[0]));}
 let change=true;while(change){change=false;for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)if(pop(P[i]&P[j])>=2){P[i]|=P[j];P.splice(j,1);change=true;break}}
 if(Ms.some(t=>P.some(p=>(p&t)===t)))return false;
 for(const p of P)for(let e=0;e<m;e++)if(!(p>>e&1)){
 const S=Ts.filter(t=>t.includes(e)&&t.filter(x=>x!==e).every(x=>p>>x&1));
 const anchors=[...new Set(S.filter(t=>t[1]!==e).map(t=>t[1]))];
 if(anchors.length>1)return false;
 if(anchors.length===1){const a=anchors[0];if(S.some(t=>t.includes(a)&&t[1]!==a))return false}
 }return true;
}
const ok=Array.from({length:1024},(_,i)=>rankok(i));let panels=0,pre=0,angles=0,survivors=0;
const patterns={};for(let d=2;d<=5;d++){const seen=new Map(),U=d+2;function gen(a){if(a.length===d){const p=[];for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)p.push(Math.sign(U-(a[j]-a[i])));seen.set(p.join(),a);return}for(let j=a.at(-1)+1;j<2*U;j++)gen([...a,j])}gen([0]);patterns[d]=[U,[...seen.values()]]}
for(let code=0;code<5**5;code++){
 let x=code,a=[];for(let i=0;i<m;i++){a.push(x%5);x=Math.floor(x/5)}
 const d=new Set(a).size;if(d<2||Math.max(...a)!==d-1)continue;
 for(let s=0;s<16;s++){panels++;const sign=[1,...Array.from({length:4},(_,j)=>1-2*(s>>j&1))];const det=(i,j)=>Math.sign(a[j]-a[i])*sign[i]*sign[j];let feasible=0;
 for(let z=0;z<tri.length;z++){const [i,j,k]=tri[z],D=[det(i,j),det(j,k),det(k,i)];if(D.every(x=>x===1)||D.every(x=>x===-1)||D.every(x=>x===0)&&new Set([sign[i],sign[j],sign[k]]).size>1)feasible|=1<<z}
 const req=pairs.filter(([i,j])=>!(a[i]===a[j]&&sign[i]!==sign[j])).map(([i,j])=>(1<<i)|(1<<j));const poss=[];
 // Include mask=0 explicitly; no missed all-pair partition.
 for(let mask=feasible;;mask=(mask-1)&feasible){if(ok[mask]&&req.every(p=>masks.some((q,i)=>(mask>>i&1)&&(p&q)===p)))poss.push(mask);if(mask===0)break}
 if(!poss.length)continue;pre++;
 const [U,ps]=patterns[d];for(const p of ps){angles++;const dot=(i,j)=>Math.sign(U-Math.abs(p[a[j]]-p[a[i]]))*sign[i]*sign[j];let allow=feasible;
 for(let z=0;z<tri.length;z++){const [i,j,k]=tri[z];if(dot(i,j)>0||dot(j,k)>0)allow&=~(1<<z)}
 for(const mask of poss)if(!(mask&~allow))survivors++;
 }
 }
}
const counts=[2,3,4,5].map(d=>patterns[d][1].length);
if(counts.join()!=='3,7,17,41'||panels!==8640||pre!==30||angles!==1230||survivors!==0)throw Error(JSON.stringify({counts,panels,pre,angles,survivors}));
console.log('PASS',counts,panels,pre,angles,survivors);
