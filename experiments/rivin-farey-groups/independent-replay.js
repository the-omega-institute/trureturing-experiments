const result=(()=>{
const A=(b,m)=>Array.from({length:m},(_,i)=>b+i),range=m=>A(0,m);
function bip(m){let f=[];for(let j=0;j<m;j++)f.push([m,j,(j+1)%m],[m+1,(j+1)%m,j]);return f}
const ico=()=>{let f=[];for(let i=0;i<5;i++){let j=(i+1)%5;f.push([10,i,j],[11,5+j,5+i],[i,5+i,j],[j,5+i,5+j])}return f};
const snub=[[0,1,3],[0,1,4],[0,3,5],[0,4,6],[2,3,5],[2,4,6],[0,5,6],[2,5,6],[7,1,3],[7,3,2],[7,2,4],[7,4,1]];
function prism(){let f=[[0,1,2],[3,4,5]];for(let i=0;i<3;i++){let j=(i+1)%3,c=6+i;f.push([c,i,j],[c,j,j+3],[c,j+3,i+3],[c,i+3,i])}return f}
function gyro(){let f=[];for(let i=0;i<4;i++){let j=(i+1)%4;f.push([8,i,j],[9,4+i,4+j],[i,4+i,j],[j,4+i,4+j])}return f}
const contract=ico().map(f=>f.map(v=>v===10?0:v===11?10:v)).filter(f=>new Set(f).size===3);
const inputs={4:[[0,1,2],[0,1,3],[0,2,3],[1,2,3]],5:bip(3),6:bip(4),7:bip(5),8:snub,9:prism(),10:gyro(),11:contract,12:ico()};

const words={
5:["rsrsrsrrsrsrs","srsrsrrsrsrsr"],
7:["rsrsrsrsrrsrsrsrs","srsrsrsrrsrsrsrsr"],
8:["rsrsrsrsrsrrsrsrsrs","srsrsrsrrsrsrsrsr"],
9:["rsrsrsrsrrsrsrsrs","srsrsrsrrsrsrsrsr"],
10:["rsrsrsrsrrsrsrsrs","srsrsrsrrsrsrsrsr"],
11:["rsrsrrsrsrsrrsrsrrsrs","srsrrsrsrrsrsrsrrsrsr"]};
words[8]=words[7];
const gcd=(a,b)=>b===0?a:gcd(b,a%b),lcm=(a,b)=>a*b/gcd(a,b);
function cross(f,g){let pairs=new Set();for(let i=0;i<f.length;i++){let a=f[i],b=f[(i+1)%f.length];pairs.add(a+','+b)}
let same=0;for(let i=0;i<g.length;i++)if(pairs.has(g[i]+','+g[(i+1)%g.length]))same++;return same}
function orientation(faces){let fs=[faces[0]],todo=faces.slice(1);while(todo.length){let k=todo.findIndex(f=>fs.some(g=>f.filter(x=>g.includes(x)).length===2));if(k<0)throw Error("not connected");let f=todo.splice(k,1)[0];if(fs.some(g=>cross(f,g)>0))f=[f[0],f[2],f[1]];if(fs.some(g=>cross(f,g)>0))throw Error("orient conflict");fs.push(f)}return fs}
const act={s:[[0n,-1n],[1n,0n]],r:[[0n,-1n],[1n,1n]]};
function matmul(A,B){return A.map(row=>B[0].map((_,j)=>row.reduce((s,x,i)=>s+x*B[i][j],0n)))}
function mat(w){return [...w].reduce((A,g)=>matmul(A,act[g]),[[1n,0n],[0n,1n]])}
function modKey(M,N){let z=M.flat().map(x=>((x%BigInt(N))+BigInt(N))%BigInt(N)),n=z.map(x=>((BigInt(N)-x)%BigInt(N)));return [z.join(','),n.join(',')].sort()[0]}
function read(n,faces){let fs=orientation(faces),d=new Map(),deg=Array(n).fill(0);for(let f of fs){for(let i=0;i<3;i++){let a=f[i],b=f[(i+1)%3],c=f[(i+2)%3],k=a+','+b;if(d.has(k))throw Error("duplicated oriented edge");d.set(k,c);deg[a]++}}
let darts=[...d.keys()],mapR=k=>{let [a,b]=k.split(',').map(Number);return b+','+d.get(k)},mapS=k=>k.split(',').reverse().join(','),R=k=>mapR(k),S=k=>mapS(k);
if(darts.some(k=>!d.has(S(k))||S(S(k))!==k||R(R(R(k)))!==k))throw Error("bad action");
let visited=new Set([darts[0]]),q=[darts[0]];while(q.length){let k=q.pop();for(let l of [S(k),R(k)])if(!visited.has(l)){visited.add(l);q.push(l)}}if(visited.size!==darts.length)throw Error("not transitive");
let per=(w,k)=>[...w].reduce((x,g)=>g==='s'?S(x):R(x),k);
let cusp=[];for(let i=0;i<n;i++){let k=darts.find(x=>Number(x.split(',')[0])===i),u=k,l=0;do{u=R(S(u));l++;if(l>deg[i]||Number(u.split(',')[0])!==i)throw Error("link")}while(u!==k);if(l!==deg[i])throw Error("link fragmented");cusp.push(l)}
let N=cusp.reduce(lcm,1),res={n,degree:deg.slice().sort((a,b)=>a-b),N,index:darts.length,chi:n-darts.length/2+faces.length};
if(words[n]){let [a,b]=words[n],p=modKey(mat(a),N),r=modKey(mat(b),N);if(p!==r)throw Error("bad matrices");let k=darts.find(k=>per(a,k)!==per(b,k));if(!k)throw Error("no witness");res.witness={matrix:p,dart:k,images:[per(a,k),per(b,k)]}}
else{
 let det1=0;for(let a=0;a<N;a++)for(let b=0;b<N;b++)for(let c=0;c<N;c++)for(let d=0;d<N;d++)if(((a*d-b*c-1)%N+N)%N===0)det1++;
 let M0=[[1n,0n],[0n,1n]],key0=modKey(M0,N),all=new Map([[key0,{M:M0,p:darts}]]),list=[key0];
 while(list.length){let k=list.pop(),{M,p}=all.get(k);for(let g of ['s','r']){let M2=matmul(M,act[g]),K=modKey(M2,N),p2=p.map(x=>g==='s'?S(x):R(x));if(all.has(K)){if(p2.some((x,i)=>x!==all.get(K).p[i]))throw Error("congruence conflict")}else{all.set(K,{M:M2,p:p2});list.push(K)}}}
 if(all.size*2!==det1||all.size!==darts.length)throw Error("wrong principal index");res.principalQuotient=all.size;
}
return res;
}
return Object.entries(inputs).map(([n,f])=>read(Number(n),f));

})();console.log(JSON.stringify(result));