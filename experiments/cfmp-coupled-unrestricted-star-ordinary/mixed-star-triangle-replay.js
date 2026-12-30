const ok=(v,m)=>{if(!v)throw Error(m)};
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]],idx=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b));
const seedSingle={"types":[3,3,4],"R":[[0,1,0,0,1,0],[1,0,1,0,0,1],[0,0,1,0,1,2],[0,0,1,0,1,2],[0,0,1,0,2,1]],"P":[[1,0,0,3,[3,2,0,1]],[0,0,0,1,[1,2,3,0]],[1,2,1,3,[1,2,3,0]],[0,2,2,1,[2,3,1,0]],[1,1,3,1,[3,1,2,0]],[2,0,4,0,[0,1,3,2]],[2,2,3,2,[1,0,2,3]],[2,3,3,3,[0,2,1,3]],[3,0,4,2,[2,3,1,0]],[4,1,4,3,[1,3,0,2]]]},seedMixed={"counts":[1,1,2],"R":[[0,1,0,0,1,0],[1,0,1,0,0,1],[0,0,1,1,2,1],[0,0,1,1,2,1],[0,0,2,0,1,2]],"P":[[1,0,0,3,[3,2,0,1]],[0,0,0,1,[1,2,3,0]],[1,2,1,3,[1,2,3,0]],[0,2,2,3,[0,1,3,2]],[1,1,3,3,[1,3,0,2]],[2,0,3,0,[0,3,2,1]],[2,1,3,1,[2,1,0,3]],[2,2,4,0,[3,2,0,1]],[3,2,4,2,[1,0,2,3]],[4,1,4,3,[1,3,0,2]]]};
function ds(n){let p=Array.from({length:n},(_,i)=>i),f=x=>p[x]===x?x:p[x]=f(p[x]);return [f,(x,y)=>p[f(x)]=f(y)]}
function incidence(R,P,verify=true){let n=R.length,[F,U]=ds(6*n),[G,V]=ds(12*n),[H,W]=ds(4*n),faces=new Set;for(let [t,a,u,b,p]of P){ok(p[a]===b&&p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2===1,"odd face");for(let k of [4*t+a,4*u+b]){ok(!faces.has(k),"face unique");faces.add(k)}for(let v=0;v<4;v++)if(v!==a){W(4*t+v,4*u+p[v]);for(let w=v+1;w<4;w++)if(w!==a){let i=idx(v,w),j=idx(p[v],p[w]);if(verify)ok(R[t][i]===R[u][j],"labels");U(6*t+i,6*u+j);let q=p[v]>p[w]?1:0;V(12*t+2*i,12*u+2*j+q);V(12*t+2*i+1,12*u+2*j+1-q)}}}return [F,G,H,faces]}
function winding(X,mask){let adj=Array.from({length:30},()=>[]);for(let [i,[t,a,u,b,p]]of X.P.entries())for(let [j,[v,w]]of E.entries())if(v!==a&&w!==a){let x=6*t+j,y=6*u+idx(p[v],p[w]);adj[x].push([y,i,1]);adj[y].push([x,i,-1])}let wind=[];for(let l of [0,1,2]){let st=X.R.flat().indexOf(l),cur=st,prev=null,d=0;do{let [y,i,s]=adj[cur].find(([y,i,s])=>!prev||!(y===prev[0]&&i===prev[1]&&s===-prev[2]));if(mask>>i&1)d+=s;prev=[cur,i,s];cur=y}while(cur!==st);wind.push(d)}return wind}
function group(X,n,mask,lows){let R=Array.from({length:n},()=>X.R).flat(),off=5*n,P=[];ok(!(mask&(1<<1|1<<2)),"cut flags");
for(let s=0;s<n;s++)for(let [i,[t,a,u,b,p]]of X.P.entries()){if(s===0&&(i===1||i===2))continue;P.push([5*s+t,a,5*((s+(mask>>i&1))%n)+u,b,p]);}
R.push([0,0,1,1,1,0],[0,0,1,1,1,0],[1,1,0,0,0,1],[1,1,0,0,0,1]);
P.push([1,2,off+1,0,[3,2,0,1]],[1,3,off,0,[2,3,1,0]],[off,1,off+1,1,[2,1,0,3]],[off,2,off+1,2,[1,0,2,3]],[0,0,off+2,0,[0,1,3,2]],[0,1,off+3,0,[1,0,2,3]],[off+2,1,off+3,1,[2,1,0,3]],[off+2,2,off+3,2,[1,0,2,3]]);
let [F,G,H,faces]=incidence(R,P),roots=new Map,ports=[];ok(faces.size===4*R.length-4,"open faces");for(let l=0;l<2;l++){let L=off+2*l,Rp=L+1;ports.push([L,Rp]);for(let j of [0,1,5]){let a=F(6*L+j);ok(a===F(6*Rp+j)&&!roots.has(a)&&G(12*L+2*j)===G(12*Rp+2*j+1)&&G(12*L+2*j+1)===G(12*Rp+2*j),"signed strand");roots.set(a,l)}}
let lr=[...new Set(R.flat().map((x,i)=>x===2?i:-1).filter(i=>i>=0).map(F))];ok(lr.length===lows,"low roots");for(let[i,r]of lr.entries()){ok(!roots.has(r),"private root");roots.set(r,2+i)}
let rr=R.map((r,t)=>r.map((x,j)=>roots.get(F(6*t+j))));ok(rr.flat().every(x=>x!==undefined),"exhaustive");incidence(rr,P);let deg=Array(2+lows).fill(0);rr.flat().forEach(x=>deg[x]++);
for(let l=0;l<deg.length;l++){let I=rr.flat().map((x,i)=>x===l?i:-1).filter(i=>i>=0),expect=l<2?3:1;ok(new Set(I.map(F)).size===expect&&new Set(I.flatMap(i=>[G(2*i),G(2*i+1)])).size===2*expect,"strand roots");}
ok(new Set(Array.from({length:4*R.length},(_,i)=>H(i))).size===1,"open corner connected");
for(let l=0;l<2;l++)for(let t of ports[l]){let r=rr[t];ok([0,1,5].every(j=>r[j]===l)&&[2,3,4].every(j=>r[j]===1-l),"actual triangle");}
let guards=deg.slice(2).map((_,i)=>rr.filter(r=>r.filter(x=>x>=2).length===1&&r.includes(i+2)).length);
ok(guards.every(x=>x===6),"six guards per low");let mix=rr.filter(r=>r.includes(2)&&r.includes(3)).length;
ok(lows===1?deg[2]===6&&mix===0:deg.slice(2).join()==="12,12"&&mix===6,"actual low degree/mix");
return {R:rr,P,ports,deg,guards,mix,wind:winding(X,mask)}}
let single=group(seedSingle,2,32,1),mixed=group(seedMixed,6,609,2);ok(single.deg.join()==="44,34,6"&&mixed.deg.join()==="96,84,12,12","group degrees");
function graph(h,edges,seed){let R=[],P=[],ports=Array.from({length:h},()=>[]),expected=Array(h).fill(0),low=h,mS=0,mM=0;for(let[i,[a,b]]of edges.entries()){let X=(i+seed)%2?mixed:single,o=R.length;if(X===single)mS++;else mM++;R.push(...X.R.map(r=>r.map(x=>x===0?a:x===1?b:low+x-2)));P.push(...X.P.map(([t,f,u,g,p])=>[t+o,f,u+o,g,p]));ports[a].push(X.ports[0].map(t=>t+o));ports[b].push(X.ports[1].map(t=>t+o));expected[a]+=X.deg[0];expected[b]+=X.deg[1];for(let z of X.deg.slice(2)){expected.push(z);low++;}}
for(let pp of ports){ok(pp.length>=2&&pp.length%2===0,"even >=2");for(let j=0;j<pp.length;j++)P.push([pp[j][1],3,pp[(j+1)%pp.length][0],3,j===1?[2,1,0,3]:[1,0,2,3]])}
let T=R.length,[F,G,H,faces]=incidence(R,P),roots=new Map,deg=new Map;ok(faces.size===4*T,"all faces");for(let [i,x]of R.flat().entries()){if(roots.has(x))ok(roots.get(x)===F(i),"same");else roots.set(x,F(i));deg.set(x,(deg.get(x)||0)+1);ok(G(2*i)!==G(2*i+1),"no flip")}ok(new Set(roots.values()).size===roots.size&&new Set(Array.from({length:12*T},(_,i)=>G(i))).size===2*roots.size,"owner ends");ok(new Set(Array.from({length:4*T},(_,i)=>H(i))).size===1,"one link");let d=[...deg.entries()].sort((a,b)=>a[0]-b[0]).map(x=>x[1]);ok(d.join()===expected.join()&&d.slice(0,h).every(x=>x>=68),"degrees");ok(T===14*mS+34*mM&&R.filter(r=>new Set(r).size===4).length===6*mM,"mixed cells");
for(let l=0;l<h;l++){let g=R.filter(r=>{let I=r.map((x,i)=>x===l?i:-1).filter(i=>i>=0);if(I.length!==3||new Set(r).size!==2)return false;let v=Array.from({length:4},(_,j)=>j).find(v=>I.every(i=>!E[i].includes(v)));return v!==undefined;});ok(g.length===4,"exact four grafts");}
for(let l=h;l<d.length;l++)ok(R.filter(r=>r.filter(x=>x>=h).length===1&&r.includes(l)).length===6,"actual guard total");
for(let r of R)for(let v=0;v<4;v++){let a=E.map(([x,y],i)=>x===v||y===v?BigInt(d[r[i]]):0n).filter(x=>x);ok(2n*(a[0]*a[1]+a[0]*a[2]+a[1]*a[2])<a[0]*a[1]*a[2],"strict");}
ok(mS>0&&mM>0&&Array.from({length:h},(_,i)=>i).every(i=>R.some(r=>!r.includes(i))),"mixed no universal");return {R,P,d,h}}


const X0=graph(3,[[0,1],[1,2],[2,0]],0),N0=X0.R.length,M0=new Set([8,103,30]),R0=[...X0.R,...X0.R],P0=[];
ok(N0===62&&X0.P.length===124,"base dimensions");
for(let s=0;s<2;s++)for(let [i,[t,f,u,g,p]]of X0.P.entries())P0.push([s*N0+t,f,((s+(M0.has(i)?1:0))%2)*N0+u,g,p]);
let [F0,G0,H0,faces0]=incidence(R0,P0),roots0=new Map,deg0=[],orig0=[],rr0=R0.map((r,t)=>r.map((x,i)=>{let y=F0(6*t+i);if(!roots0.has(y)){roots0.set(y,roots0.size);deg0.push(0);orig0.push(x)}let k=roots0.get(y);ok(orig0[k]===x,"original owner consistent");deg0[k]++;return k}));
ok(faces0.size===4*R0.length&&new Set(Array.from({length:4*R0.length},(_,i)=>H0(i))).size===1,"closed link connected");
incidence(rr0,P0);for(let l=0;l<deg0.length;l++){let I=rr0.flat().map((x,i)=>x===l?i:-1).filter(i=>i>=0);ok(new Set(I.flatMap(i=>[G0(2*i),G0(2*i+1)])).size===2&&I.every(i=>G0(2*i)!==G0(2*i+1)),"unreversed owner ends")}
ok(new Set(Array.from({length:12*R0.length},(_,i)=>G0(i))).size===2*deg0.length,"all endpoints");
let hi0=orig0.map((o,i)=>o<X0.h?i:-1).filter(x=>x>=0),tri0=Array.from({length:deg0.length},()=>[0,0,0]),guard0=Array(deg0.length).fill(0),mixed0=0;
for(let r of rr0){let seen=new Set;for(let i=0;i<4;i++){let I=E.map(([a,b],j)=>a!==i&&b!==i?j:-1).filter(j=>j>=0),l=r[I[0]];if(orig0[l]<X0.h&&I.every(j=>r[j]===l)){ok(!seen.has(l)&&r.filter(y=>y===l).length===3,"distinct actual triangle cells");seen.add(l);tri0[l][0]++;let C=E.map(([a,b],j)=>a===i||b===i?j:-1).filter(j=>j>=0);if(C.every(j=>r[j]===r[C[0]]))tri0[l][1]++;}}
if(r.every(j=>orig0[j]<X0.h))for(let i=0;i<4;i++){let I=E.map(([a,b],j)=>a===i||b===i?j:-1).filter(j=>j>=0),l=r[I[0]];if(I.every(j=>r[j]===l)){ok(!seen.has(l)&&r.filter(y=>y===l).length===3,"distinct actual star/triangle cell per owner");seen.add(l);tri0[l][2]++;}}
let lo=r.filter(l=>orig0[l]>=X0.h);if(lo.length===1)guard0[lo[0]]++;if(new Set(lo).size>=2)mixed0++;
for(let v=0;v<4;v++){let a=E.map(([x,y],i)=>x===v||y===v?BigInt(deg0[r[i]]):0n).filter(x=>x);ok(2n*(a[0]*a[1]+a[0]*a[2]+a[1]*a[2])<a[0]*a[1]*a[2],"strict angle");}}
ok(deg0.join()==="156,130,130,6,128,128,12,12,6,6,12,12,6"&&orig0.join()==="0,1,1,3,2,2,4,5,6,3,4,5,6","actual orbit degrees");
ok(hi0.every(i=>tri0[i][0]+tri0[i][2]>=3)&&orig0.every((o,i)=>o<X0.h||guard0[i]===6)&&hi0.filter(i=>tri0[i][0]===0&&tri0[i][2]===4).length===2,"actual mixed witness");
ok(deg0.some((d,i)=>d>X0.d[orig0[i]])&&R0.length===124&&2*deg0.length-2*R0.length===-222&&Math.min(...deg0)===6&&mixed0===12,"branched not base cover; actual min6/Euler/mixed");
console.log(JSON.stringify({mask:[...M0],orig:orig0,deg:deg0,tri:tri0,guards:guard0,tets:R0.length,euler:2*deg0.length-2*R0.length,mixed:mixed0}));
