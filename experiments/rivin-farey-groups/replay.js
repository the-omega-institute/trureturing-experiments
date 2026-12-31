// Exact Farey ideal triangle dart monodromy and congruence classification for volume-maximal types.
const results=(()=>{

const A=(b,m)=>Array.from({length:m},(_,i)=>b+i),range=m=>A(0,m);
function bip(m){let f=[];for(let j=0;j<m;j++)f.push([m,j,(j+1)%m],[m+1,(j+1)%m,j]);return f}
const ico=()=>{let f=[];for(let i=0;i<5;i++){let j=(i+1)%5;f.push([10,i,j],[11,5+j,5+i],[i,5+i,j],[j,5+i,5+j])}return f};
const snub=[[0,1,3],[0,1,4],[0,3,5],[0,4,6],[2,3,5],[2,4,6],[0,5,6],[2,5,6],[7,1,3],[7,3,2],[7,2,4],[7,4,1]];
function prism(){let f=[[0,1,2],[3,4,5]];for(let i=0;i<3;i++){let j=(i+1)%3,c=6+i;f.push([c,i,j],[c,j,j+3],[c,j+3,i+3],[c,i+3,i])}return f}
function gyro(){let f=[];for(let i=0;i<4;i++){let j=(i+1)%4;f.push([8,i,j],[9,4+i,4+j],[i,4+i,j],[j,4+i,4+j])}return f}
const contract=ico().map(f=>f.map(v=>v===10?0:v===11?10:v)).filter(f=>new Set(f).size===3);
const inputs={4:[[0,1,2],[0,1,3],[0,2,3],[1,2,3]],5:bip(3),6:bip(4),7:bip(5),8:snub,9:prism(),10:gyro(),11:contract,12:ico()};
function orient(n,faces){let inc=new Map();for(let [i,f] of faces.entries())for(let k=0;k<3;k++){let a=f[k],b=f[(k+1)%3],key=Math.min(a,b)+','+Math.max(a,b);if(!inc.has(key))inc.set(key,[]);inc.get(key).push([i,a<b?1:-1])}
if(inc.size!==3*n-6||faces.length!==2*n-4||[...inc.values()].some(a=>a.length!==2))throw Error('not sphere edge count '+n);
let adj=faces.map(()=>[]);for(let [[i,x],[j,y]] of inc.values()){adj[i].push([j,-x*y]);adj[j].push([i,-x*y])}
let signs=faces.map(()=>0);signs[0]=1;let q=[0];for(let i of q)for(let [j,x] of adj[i]){let s=x*signs[i];if(signs[j]&&signs[j]!==s)throw Error('orientation');if(!signs[j]){signs[j]=s;q.push(j)}}if(q.length!==faces.length)throw Error('disconnected');
return faces.map((f,i)=>signs[i]>0?f:[f[0],f[2],f[1]])}
function perms(n,faces){let f=orient(n,faces),d=[],lookup=new Map();for(let i=0;i<f.length;i++)for(let k=0;k<3;k++){let a=f[i][k],b=f[i][(k+1)%3];lookup.set(a+','+b,d.length);d.push([a,b])}
let R=d.map((_,i)=>3*Math.floor(i/3)+(i+1)%3),S=d.map(([a,b])=>lookup.get(b+','+a));if(S.some((j,i)=>S[j]!==i||j===i))throw Error('S');if(R.some((j,i)=>R[R[j]]!==i))throw Error('R');
let T=d.map((_,i)=>R[S[i]]),seen=new Set(),lens=[];for(let i=0;i<d.length;i++)if(!seen.has(i)){let j=i,c=0;do{seen.add(j);c++;j=T[j]}while(j!==i);lens.push(c)}
let deg=Array(n).fill(0);for(let [a,b] of d)deg[a]++;
if(lens.slice().sort((a,b)=>a-b).join()!==deg.slice().sort((a,b)=>a-b).join())throw Error('cusp degree check');
return {R,S,lens:lens.sort((a,b)=>a-b)}}
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
function checkCong(n,faces){let {R,S,lens}=perms(n,faces),N=lens.reduce(lcm,1),m=x=>(x%N+N)%N;
let norm=M=>{let H=M.map(x=>m(-x));return M.join(',')<=H.join(',')?M:H};
let key=M=>M.join(','), mul=(M,g)=>{let [a,b,c,d]=M;return norm(g==='s'?[m(b),m(-a),m(d),m(-c)]:[m(b),m(b-a),m(d),m(d-c)])};
let I=norm([1,0,0,1]),id=range(R.length),nodes=[{M:I,p:id,w:''}],seen=new Map([[key(I),0]]);
let apply=(p,g)=>p.map(x=>(g==='s'?S:R)[x]),same=(a,b)=>a.every((x,i)=>x===b[i]);let witness=null;
outer:for(let i=0;i<nodes.length;i++)for(let g of 'sr'){let cur=nodes[i],M=mul(cur.M,g),p=apply(cur.p,g),k=key(M);
if(seen.has(k)){let old=nodes[seen.get(k)];if(!same(p,old.p)){witness={w1:cur.w+g,w2:old.w,matrix:M,dart:p.findIndex((x,i)=>x!==old.p[i])};break outer}}
else{seen.set(k,nodes.length);nodes.push({M,p,w:cur.w+g})}}
if(witness){function evalw(w){let M=I,p=id;for(let g of w){M=mul(M,g);p=apply(p,g)}return {M,p}}let a=evalw(witness.w1),b=evalw(witness.w2);if(key(a.M)!==key(b.M)||same(a.p,b.p))throw Error('witness replay');witness.images=[a.p[witness.dart],b.p[witness.dart]]}
return {n,index:R.length,N,cusp:lens,congruenceAtLevel:!witness,visited:nodes.length,witness}}
return Object.entries(inputs).map(([n,f])=>checkCong(+n,f));

})();
if(results.map(x=>x.congruenceAtLevel?1:0).join()!=='1,0,1,0,0,0,0,0,1')throw Error('classification');
console.log(JSON.stringify(results));
