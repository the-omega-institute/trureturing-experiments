const ck=(x,m)=>{if(!x)throw Error(m)};
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]], idx=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b)),pop=x=>{let n=0;for(;x;x&=x-1)n++;return n},slots=M=>E.map((_,i)=>i).filter(i=>M>>i&1);
const opp=[9,18,36],ts=[];for(let v=0;v<4;v++){let s=slots(63).filter(i=>E[i].includes(v)).reduce((m,i)=>m|(1<<i),0);ts.push(s,63^s)}
const paths=Array.from({length:64},(_,i)=>i).filter(M=>pop(M)===3&&Array.from({length:4},(_,v)=>slots(M).filter(i=>E[i].includes(v)).length).sort().join()==="1,1,2,2");
const cycles=opp.map(m=>63^m);
function options(M,H,W,single){let A=[];function add(A0,w){if((A0&M)===A0)A.push([A0,w]);}for(let m of ts)add(m,W[0]);if(H){for(let m of paths)add(m,W[1]);for(let m of cycles)add(m,W[2]);for(let m of opp)if((m&M)===m){add(m,W[3]);if(single)for(let i of slots(m))add(1<<i,W[4])}}return A}
function best(A){let dp=Array(64).fill(-1000);dp[0]=0;for(let [m,w] of A)for(let u=0;u<64;u++)if(!(u&m))dp[u|m]=Math.max(dp[u|m],dp[u]+w);return Math.max(...dp)}
function dual(M,H,W){let I=slots(M),n=I.length,paired=opp.filter(o=>(o&M)===o).reduce((s,x)=>s|x,0),D=Array(6).fill(0),A=options(M,H,W,true);if(!H){if(A.length){let c=A.reduce((s,[m])=>s&m,63);ck(c!==0,"all T share one slot");D[slots(c)[0]]=2*W[0]}return D}
if(n<=2){for(let i of slots(paired))D[i]=2*W[4];return D}
if(W[0]===3){for(let i of I)D[i]=2;return D}
if(n===3&&!paired){D[I[0]]=16;return D}
for(let i of I)D[i]=(paired>>i&1)?6:n===4?5:4;return D}
let counts={};for(let M=0;M<64;M++)for(let H of [false,true])for(let W of [[8,8,12,6,3],[3,3,4,2,1]]){if(!H&&M===63)continue;let A=options(M,H,W,true),v=best(A),D=dual(M,H,W);for(let [m,w]of A)ck(slots(m).reduce((s,i)=>s+D[i],0)>=2*w,"dual cap");ck(D.reduce((a,b)=>a+b,0)===2*v,"primal-dual");let key=[H,W[0],pop(M),v].join(":");counts[key]=(counts[key]||0)+1;}
const R=[[0,1,1,0,0,0],[1,0,0,1,1,1],[0,0,1,1,1,0],[0,1,1,0,1,1],[2,1,1,0,1,0],[2,1,0,0,1,1],[2,0,0,1,1,1],[2,0,1,1,0,1],[2,1,1,1,1,0],[2,1,1,1,0,1]],P=[[4,2,5,3,[0,1,3,2]],[5,2,6,3,[0,1,3,2]],[6,2,7,3,[0,1,3,2]],[7,2,8,3,[0,1,3,2]],[8,2,9,3,[0,1,3,2]],[9,2,4,3,[0,1,3,2]],[9,1,6,0,[3,0,1,2]],[8,1,1,0,[1,0,2,3]],[2,3,0,0,[1,2,3,0]],[9,0,4,1,[1,3,0,2]],[8,0,1,2,[2,0,3,1]],[7,1,3,1,[3,1,2,0]],[7,0,5,0,[0,2,1,3]],[3,3,3,0,[2,3,1,0]],[3,2,2,1,[0,2,1,3]],[2,2,0,1,[2,3,1,0]],[2,0,1,3,[3,2,0,1]],[6,1,0,2,[1,2,3,0]],[5,1,4,0,[3,0,1,2]],[1,1,0,3,[1,3,0,2]]];
function ds(n){let p=Array.from({length:n},(_,i)=>i),f=x=>p[x]===x?x:p[x]=f(p[x]);return [f,(x,y)=>p[f(x)]=f(y)]}
let [F,U]=ds(60),[G,V]=ds(120),[H,W]=ds(40),[J,K]=ds(10),faces=new Set;
for(let [t,a,u,b,p]of P){ck(p[a]===b&&new Set(p).size===4&&p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2===1,"odd face");K(t,u);for(let k of [4*t+a,4*u+b]){ck(!faces.has(k),"face unique");faces.add(k)}for(let v=0;v<4;v++)if(v!==a){W(4*t+v,4*u+p[v]);for(let w=v+1;w<4;w++)if(w!==a){let i=idx(v,w),j=idx(p[v],p[w]);ck(R[t][i]===R[u][j],"actual labels");U(6*t+i,6*u+j);let q=p[v]>p[w]?1:0;V(12*t+2*i,12*u+2*j+q);V(12*t+2*i+1,12*u+2*j+1-q);}}}
let deg=[0,0,0];for(let l=0;l<3;l++){let I=R.flatMap((r,t)=>r.map((x,i)=>x===l?6*t+i:-1)).filter(i=>i>=0);deg[l]=I.length;ck(new Set(I.map(F)).size===1&&new Set(I.flatMap(i=>[G(2*i),G(2*i+1)])).size===2&&I.every(i=>G(2*i)!==G(2*i+1)),"actual owner/ends")}
ck(deg.join()==="21,33,6"&&faces.size===40&&new Set(Array.from({length:10},(_,i)=>J(i))).size===1&&new Set(Array.from({length:40},(_,i)=>H(i))).size===1,"actual topology");
for(let r of R)for(let v=0;v<4;v++){let a=E.map(([x,y],i)=>x===v||y===v?BigInt(deg[r[i]]):0n).filter(x=>x);ck(3001n*(a[0]*a[1]+a[0]*a[2]+a[1]*a[2])<1500n*a[0]*a[1]*a[2],"strict target share")}
function wt(h,H,single){return R.reduce((s,r)=>{let M=r.reduce((m,x,i)=>m|(x===h?1<<i:0),0);return s+best(options(M,r.every(x=>H.has(x)),[8,8,12,6,3],single))},0)}
function pred(H,single){return [...H].every(h=>wt(h,H,single)>=24)&&deg.every((_,l)=>H.has(l)||R.filter(r=>r.filter(x=>!H.has(x)).length===1&&r.includes(l)).length>=6)}
let old=[],now=[];for(let m=0;m<8;m++){let H=new Set(deg.map((_,i)=>i).filter(i=>m>>i&1));if(pred(H,false))old.push(m);if(pred(H,true))now.push(m)}ck(old.length===0&&now.join()==="3","strict core extension");
let h=new Set([0,1]),before=[wt(0,h,false),wt(1,h,false)],after=[wt(0,h,true),wt(1,h,true)];ck(before[0]===22&&after[0]===25,"new half-opposite dependence");
console.log({local:254,counts,tets:10,deg,euler:-14,old,now,before,after});
