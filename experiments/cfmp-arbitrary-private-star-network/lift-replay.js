const rows=[[0,1,0,0,1,0],[1,0,1,0,0,1],[1,2,2,0,0,1],[1,1,0,2,0,2],[2,1,1,2,0,1]],es=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],pairs=[[1,0,0,3,[3,2,0,1]],[3,3,4,1,[0,3,2,1]],[2,3,4,3,[0,2,1,3]],[0,0,0,1,[1,2,3,0]],[2,2,4,2,[0,3,2,1]],[0,2,3,2,[3,1,2,0]],[1,2,1,3,[1,2,3,0]],[2,0,1,1,[1,3,0,2]],[3,0,2,1,[1,3,0,2]],[4,0,3,1,[1,0,2,3]]],graft=[[1,2,6,0,[3,2,0,1]],[1,3,5,0,[2,3,1,0]],[5,1,6,1,[2,1,0,3]],[5,2,6,2,[1,0,2,3]],[0,0,7,0,[0,1,3,2]],[0,1,8,0,[1,0,2,3]],[7,1,8,1,[2,1,0,3]],[7,2,8,2,[1,0,2,3]]];
const assert=(x,m)=>{if(!x)throw Error(m)};
const ek=(x,y)=>es.findIndex(([a,b])=>a===x&&b===y||a===y&&b===x);
function dsu(n){let p=Array.from({length:n},(_,i)=>i);let f=x=>p[x]===x?x:p[x]=f(p[x]);return [f,(x,y)=>p[f(x)]=f(y)]}
function incidence(R,P){let T=R.length,[F,U]=dsu(6*T),[G,V]=dsu(12*T),[H,W]=dsu(4*T),used=new Set;
for(let [t,a,u,b,p] of P){assert(p[a]===b&&p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2===1,'odd');for(let key of [4*t+a,4*u+b]){assert(!used.has(key),'dup');used.add(key)}for(let v=0;v<4;v++)if(v!==a){W(4*t+v,4*u+p[v]);for(let w=v+1;w<4;w++)if(w!==a){let i=ek(v,w),j=ek(p[v],p[w]);assert(R[t][i]===R[u][j],'face');U(6*t+i,6*u+j);let q=p[v]>p[w]?1:0;V(12*t+2*i,12*u+2*j+q);V(12*t+2*i+1,12*u+2*j+1-q)}}}
return [F,G,H,used];}
function openCheck(){let R=[...rows,[0,0,1,1,1,0],[0,0,1,1,1,0],[1,1,0,0,0,1],[1,1,0,0,0,1]],P=[...pairs.filter((_,i)=>i!==3&&i!==6),...graft],[F,G,H,used]=incidence(R,P);assert(used.size===32,'four open ports');
for(let [L,Rp,lab] of [[5,6,0],[7,8,1]]){let a=[0,1,5];assert(new Set(a.map(i=>F(6*L+i))).size===3,'three strands');for(let i of a){assert(F(6*L+i)===F(6*Rp+i),'same slot');for(let j=0;j<2;j++)assert(G(12*L+2*i+j)===G(12*Rp+2*i+1-j)&&G(12*L+2*i+j)!==G(12*Rp+2*i+j),'reverse');}let I=R.flat().map((x,i)=>x===lab?i:-1).filter(i=>i>=0);assert(new Set(I.map(F)).size===3&&new Set(I.flatMap(i=>[G(2*i),G(2*i+1)])).size===6,'all strands');}
let I=R.flat().map((x,i)=>x===2?i:-1).filter(i=>i>=0);assert(new Set(I.map(F)).size===1&&new Set(I.flatMap(i=>[G(2*i),G(2*i+1)])).size===2,'low');assert(new Set(Array.from({length:36},(_,i)=>H(i))).size===1,'open link');}
function panel(h,edges,ns){let m=edges.length,N=ns.reduce((a,b)=>a+b,0),R=[],P=[],ports=Array.from({length:h},()=>[]);for(let [j,n] of ns.entries()){assert(n>=1&&Number.isInteger(n));let o=R.length,[A,B]=edges[j];assert(A!==B);for(let s=0;s<n;s++){for(let r of rows)R.push(r.map(x=>x===0?A:x===1?B:h+j));for(let [i,[t,a,u,b,p]] of pairs.entries()){if((i===3||i===6)&&s===0)continue;P.push([o+5*s+t,a,o+5*((s+(i===4?1:0))%n)+u,b,p]);}}
let a=R.length;ports[A].push([a,a+1]);ports[B].push([a+2,a+3]);R.push([A,A,B,B,B,A],[A,A,B,B,B,A],[B,B,A,A,A,B],[B,B,A,A,A,B]);for(let [t,f,u,g,p] of graft)P.push([t<5?o+t:a+t-5,f,u<5?o+u:a+u-5,g,p]);}
for(let pp of ports){let d=pp.length;assert(d>=2&&d%2===0,'even degree');for(let i=0;i<d;i++)P.push([pp[i][1],3,pp[(i+1)%d][0],3,i===1?[2,1,0,3]:[1,0,2,3]]);}
let T=R.length,[F,G,H,used]=incidence(R,P);assert(used.size===4*T,'all face');let owner=new Map,deg=Array(h+m).fill(0);R.flat().forEach((x,i)=>{let r=F(i);if(owner.has(x))assert(owner.get(x)===r,'owner split');else owner.set(x,r);deg[x]++});assert(new Set(owner.values()).size===h+m,'owner merge');assert(new Set(Array.from({length:12*T},(_,i)=>G(i))).size===2*(h+m),'no flip');assert(new Set(Array.from({length:4*T},(_,i)=>H(i))).size===1,'one link');let D=Array(h).fill(0);edges.forEach(([A,B],i)=>{D[A]+=12*(ns[i]+1);D[B]+=12*(ns[i]+1)});assert(D.every((x,i)=>deg[i]===x)&&deg.slice(h).every((x,i)=>x===6*ns[i]),'degrees');
for(let r of R)for(let v=0;v<4;v++){let d=es.map(([x,y],i)=>x===v||y===v?BigInt(deg[r[i]]):0n).filter(x=>x);assert(2n*(d[0]*d[1]+d[0]*d[2]+d[1]*d[2])<d[0]*d[1]*d[2],'strict');}
let universal=Array.from({length:h},(_,i)=>i).filter(i=>R.every(r=>r.includes(i)));return [T,deg,2*(h+m)-2*T,universal]}
openCheck();
function baseCheck(){
 let adj=Array.from({length:30},()=>[]);for(let [i,[t,a,u,b,p]] of pairs.entries())for(let [j,[v,w]] of es.entries())if(v!==a&&w!==a){let k=ek(p[v],p[w]),x=6*t+j,y=6*u+k,q=p[v]>p[w]?1:0;adj[x].push([y,i,1,q]);adj[y].push([x,i,-1,q]);}
 assert(adj.every(a=>a.length===2),'edge circuits');for(let lab of [0,1,2]){let I=rows.flat().map((x,i)=>x===lab?i:-1).filter(i=>i>=0),start=I[0],prev=-1,cur=start,seq=[],seen=new Set,sg=0,rev=0;do{assert(!seen.has(cur),'simple circuit');seen.add(cur);let e=adj[cur].find(x=>x[0]!==prev);assert(!!e,'next');seq.push(e[1]);if(e[1]===4)sg+=e[2];rev^=e[3];prev=cur;cur=e[0];}while(cur!==start);assert(seen.size===I.length&&rev===0,'base circuit');assert(sg===[1,1,-1][lab],'wind');if(lab<2){let k=lab===0?3:6,ix=seq.map((x,i)=>x===k?i:-1).filter(i=>i>=0);assert(ix.length===2&&((ix[1]-ix[0]===1)||(ix[0]===0&&ix[1]===seq.length-1))&&seq.filter(x=>x===(lab===0?6:3)).length===1,'consecutive cut');}else assert(!seq.includes(3)&&!seq.includes(6),'low untouched');}
 let [F,U]=dsu(20);for(let [i,[t,a,u,b,p]] of pairs.entries())if(i!==4&&i!==3&&i!==6)for(let v=0;v<4;v++)if(v!==a)U(4*t+v,4*u+p[v]);let big=F(0);assert(F(2)!==big&&F(5)!==big&&F(2)===F(5)&&Array.from({length:20},(_,i)=>i).filter(i=>F(i)!==big).join(',')==='2,5','corner cut');
 let [G,V]=dsu(20);for(let [i,[t,a,u,b,p]] of pairs.entries())if(i!==4)for(let v=0;v<4;v++)if(v!==a)V(4*t+v,4*u+p[v]);assert(new Set(Array.from({length:20},(_,i)=>G(i))).size===1,'normal other sheets');
}
baseCheck();

let cases=0,cells=0;function run(h,edges){for(let z=0;z<9;z++){let ns=edges.map((_,i)=>1+((i*3+z*5)%7));let p=panel(h,edges,ns);assert(!p[3].length,'no universal');cases++;cells+=p[0];}}
for(let h=3;h<=10;h++)run(h,Array.from({length:h},(_,i)=>[i,(i+1)%h]));
for(let h of [3,5,7,9]){let E=[];for(let i=0;i<h;i++)for(let j=i+1;j<h;j++)E.push([i,j]);run(h,E);}
for(let a of [2,4,6])for(let b of [2,4,6]){let E=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)E.push([i,a+j]);run(a+b,E);}
let example=panel(4,[[0,1],[1,2],[2,3],[3,0]],[1,2,3,4]);
console.log(JSON.stringify({cases,cells,example}));