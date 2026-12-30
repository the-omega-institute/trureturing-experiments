const n=7,N=14,all=(1<<N)-1;const mod=(a,n)=>((a%n)+n)%n,dir=(a,b)=>mod(b-a,N),sg=(p,a,b)=>Math.sign(7-Math.min(mod(p[a]-p[b],28),mod(p[b]-p[a],28))),goodGap=p=>p.every((x,i)=>mod(p[(i+1)%N]-x,28)<7);
const reps=new Map;let raw=0;function key(D){let best=null;for(let r=0;r<N;r++)for(let s of [-1,1]){let k="";for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)k+=(D[mod(r+s*i,N)][mod(r+s*j,N)]+1);if(best===null||k<best)best=k;}return best}
function comb(a,last){if(a.length===n){const p=[...a,...a.map(x=>x+14)];if(!goodGap(p))return;const D=p.map((_,i)=>p.map((_,j)=>sg(p,i,j)));raw++;let k=key(D);if(!reps.has(k))reps.set(k,D);return}for(let j=last+1;j<=14-(n-a.length);j++)comb([...a,j],j)}comb([0],0);
function perms(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[v,...p]));}
const supp=[];function support(a,k){if(a.length===k){if(a.some((x,i)=>i+1<a.length&&a.slice(i+1).includes(mod(x+n,N))))return;if(a.every((x,i)=>dir(x,a[(i+1)%a.length])<n))supp.push(...perms(a));return}for(let j=a.length?a.at(-1)+1:0;j<N;j++)support([...a,j],k)}support([],3);support([],4);
function checkOrder(p,D){let l=p.length;if(p.slice(0,-1).some((x,i)=>D[x][p[i+1]]>=0))return false;
for(let i=0;i<l;i++)for(let j=i+1;j<l;j++)for(let k=j+1;k<l;k++){let a=p[i],b=p[j],c=p[k],o=D[a][c],u=D[a][b],v=D[b][c];if(o<u||o<v||o===0&&(u===0||v===0))return false;
for(let [x,y,z] of [[a,b,c],[c,b,a]]){let i1=dir(x,y),i2=dir(x,z);if(i1<n&&i2<n&&i2>i1||i1>n&&i2>n&&i2<i1)return false;}}
if(l===4&&((dir(p[0],p[1])<n)!==(dir(p[2],p[3])<n)))return false;
for(let i=0;i<l;i++)for(let j=i+1;j<l;j++){let a=p[i],b=p[j];if(dir(a,b)===1||dir(b,a)===1){if(l!==4||i!==0||j!==3)return false;let q=dir(a,b)===1?p:[...p].reverse();if(!(dir(q[0],q[1])<n&&dir(q[3],q[2])>n))return false;}}
return true;}
const fac=[1n];for(let i=1;i<=N;i++)fac.push(fac[i-1]*BigInt(i));let covered=0n;const totals={reps:reps.size,raw,supports:supp.length,panels:0,empty:0,nodes:0,dead:0,surv:0,overlap:0};let sample=null,by=[];
function solve(D){let req=[];let ix=D.map(()=>Array(N).fill(-1));for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)if(D[a][b]>0){ix[a][b]=ix[b][a]=req.length;req.push([])}
for(let p of supp){if(!checkOrder(p,D))continue;let pre=Array(N).fill(0),m=0;for(let k of p){pre[k]=m;m|=1<<k;}for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++){let r=ix[p[i]][p[j]];if(r>=0)req[r].push(pre)}}
if(req.some(x=>!x.length)){totals.empty++;covered+=fac[N];return}let p=[],count=0,over=0;const seen=new Set;function dfs(mask,domains){totals.nodes++;if(mask===all){totals.surv++;count++;let pos=Array(N);p.forEach((v,i)=>pos[v]=i);let I=Array.from({length:n},(_,i)=>({l:Math.min(pos[i],pos[i+n]),h:Math.max(pos[i],pos[i+n]),e:pos[i]>pos[i+n]?i:i+n}));if(I.every((a,i)=>I.some((b,j)=>i!==j&&D[a.e][b.e]<0&&Math.max(a.l,b.l)<Math.min(a.h,b.h)))){totals.overlap++;over++;sample={D,p:p.slice()}}return}
for(let k=0;k<N;k++)if(!(mask>>k&1)){let nd=[],ok=true;for(let dom of domains){let d=dom.filter(pr=>(pr[k]&mask)===pr[k]);if(!d.length){ok=false;break}nd.push(d)}if(!ok){totals.dead++;covered+=fac[N-p.length-1];continue}p.push(k);dfs(mask|1<<k,nd);p.pop()}}
dfs(0,req);if(count)by.push([count,over])}
for(let D of reps.values()){totals.panels++;solve(D)}
if(covered+BigInt(totals.surv)!==BigInt(reps.size)*fac[N])throw Error('coverage');if(totals.reps!==24||totals.raw!==1667||totals.supports!==7140||totals.nodes!==45158||totals.dead!==329092||totals.surv!==0)throw Error('census');console.log(JSON.stringify({totals,covered:String(covered),by,sample}))
