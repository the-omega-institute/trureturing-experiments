const {rows,es,pairs}={"rows":[[0,1,0,0,1,0],[1,0,1,0,0,1],[1,2,2,0,0,1],[1,1,0,2,0,2],[2,1,1,2,0,1]],"es":[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],"pairs":[[1,0,0,3,[3,2,0,1]],[3,3,4,1,[0,3,2,1]],[2,3,4,3,[0,2,1,3]],[0,0,0,1,[1,2,3,0]],[2,2,4,2,[0,3,2,1]],[0,2,3,2,[3,1,2,0]],[1,2,1,3,[1,2,3,0]],[2,0,1,1,[1,3,0,2]],[3,0,2,1,[1,3,0,2]],[4,0,3,1,[1,0,2,3]]]};
const graft=[[1,2,6,0,[3,2,0,1]],[1,3,5,0,[2,3,1,0]],[5,1,6,1,[2,1,0,3]],[5,2,6,2,[1,0,2,3]]];
const assert=(x,m)=>{if(!x)throw Error(m)};
const ek=(x,y)=>es.findIndex(([a,b])=>a===x&&b===y||a===y&&b===x);
function dsu(n){let p=Array.from({length:n},(_,i)=>i);let f=x=>p[x]===x?x:p[x]=f(p[x]);return [f,(x,y)=>p[f(x)]=f(y)]}
function panel(ns){let m=ns.length,N=ns.reduce((a,b)=>a+b,0),R=[],P=[],ports=[],low=m+1;assert(m%2===0&&ns.every(n=>n%2===1));for(let [j,n] of ns.entries()){let o=R.length,B=j+1;for(let s=0;s<n;s++){for(let r of rows)R.push(r.map(x=>x===0?0:x===1?B:low));low++;for(let [i,[t,a,u,b,p]] of pairs.entries()){if(i===6&&s===0)continue;P.push([o+5*s+t,a,o+5*((s+(i===0?1:0))%n)+u,b,p]);}}
let a=R.length,b=a+1;ports.push([a,b]);for(let i=0;i<2;i++)R.push([0,0,B,B,B,0]);for(let [t,f,u,g,p] of graft)P.push([t<5?o+t:a+t-5,f,u<5?o+u:a+u-5,g,p]);}
for(let i=0;i<m;i++)P.push([ports[i][1],3,ports[(i+1)%m][0],3,i===1?[2,1,0,3]:[1,0,2,3]]);
let T=R.length,[F,U]=dsu(6*T),[G,V]=dsu(12*T),[H,W]=dsu(4*T),used=new Set;
for(let [t,a,u,b,p] of P){assert(p[a]===b&&p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2===1,'odd');for(let key of [4*t+a,4*u+b]){assert(!used.has(key),'dup');used.add(key)}for(let v=0;v<4;v++)if(v!==a){W(4*t+v,4*u+p[v]);for(let w=v+1;w<4;w++)if(w!==a){let i=ek(v,w),j=ek(p[v],p[w]);assert(R[t][i]===R[u][j],'face');U(6*t+i,6*u+j);let q=p[v]>p[w]?1:0;V(12*t+2*i,12*u+2*j+q);V(12*t+2*i+1,12*u+2*j+1-q)}}}
assert(used.size===4*T,'all face');let owner=new Map,deg=Array(m+N+1).fill(0);R.flat().forEach((x,i)=>{let r=F(i);if(owner.has(x))assert(owner.get(x)===r,'owner split');else owner.set(x,r);deg[x]++});assert(new Set(owner.values()).size===m+N+1,'owner merge');assert(new Set(Array.from({length:12*T},(_,i)=>G(i))).size===2*(m+N+1),'no flip');assert(new Set(Array.from({length:4*T},(_,i)=>H(i))).size===1,'one link');assert(deg[0]===12*N+6*m&&ns.every((n,i)=>deg[i+1]===12*n+6)&&deg.slice(m+1).every(x=>x===6),'degrees');
for(let r of R)for(let v=0;v<4;v++){let d=es.map(([x,y],i)=>x===v||y===v?BigInt(deg[r[i]]):0n).filter(x=>x);assert(2n*(d[0]*d[1]+d[0]*d[2]+d[1]*d[2])<d[0]*d[1]*d[2],'strict');}
return [T,deg,2*(m+N+1)-2*T]}
function openCheck(){
 let R=[...rows,[0,0,1,1,1,0],[0,0,1,1,1,0]],P=[...pairs.filter((_,i)=>i!==6),...graft];
 let [F,U]=dsu(42),[G,V]=dsu(84),[H,W]=dsu(28);
 for(let [t,a,u,b,p] of P)for(let v=0;v<4;v++)if(v!==a){W(4*t+v,4*u+p[v]);for(let w=v+1;w<4;w++)if(w!==a){let i=ek(v,w),j=ek(p[v],p[w]),q=p[v]>p[w]?1:0;assert(R[t][i]===R[u][j],'open face');U(6*t+i,6*u+j);V(12*t+2*i,12*u+2*j+q);V(12*t+2*i+1,12*u+2*j+1-q);}}
 let a=[0,1,5],A=new Set(a.map(i=>F(30+i)));
 assert(A.size===3,'three strands');for(let i of a){assert(F(30+i)===F(36+i),'same slot');for(let j=0;j<2;j++)assert(G(60+2*i+j)===G(72+2*i+1-j)&&G(60+2*i+j)!==G(72+2*i+j),'reversed ends')}
 for(let label of [0,1,2]){let I=R.flat().map((x,i)=>x===label?i:-1).filter(i=>i>=0);assert(new Set(I.map(i=>F(i))).size===(label===0?3:1),'all open edges');assert(new Set(I.flatMap(i=>[G(2*i),G(2*i+1)])).size===(label===0?6:2),'no internal reversal')}
 assert(new Set(Array.from({length:28},(_,i)=>H(i))).size===1,'open corner connected');}
openCheck();
let cases=0,cells=0;for(let m=2;m<=10;m+=2)for(let z=0;z<21;z++){let ns=Array.from({length:m},(_,i)=>1+2*((i*3+z*5)%9));let p=panel(ns);cases++;cells+=p[0]}console.log(JSON.stringify({cases,cells,example:panel([1,3,5,7])}));
