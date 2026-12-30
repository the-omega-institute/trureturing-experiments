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
ok(mS>0&&mM>0&&Array.from({length:h},(_,i)=>i).every(i=>R.some(r=>!r.includes(i))),"mixed no universal");return [T,d,2*h-26*mS-64*mM]}
let cases=0,tets=0;function run(h,ed){for(let s=0;s<2;s++){let p=graph(h,ed,s);cases++;tets+=p[0]}}
for(let h=3;h<=10;h++){let ed=[];for(let i=0;i<h;i++)ed.push([i,(i+1)%h]);run(h,ed)}

let example=graph(3,[[0,1],[1,2],[2,0]],0);
// Exact common-denominator rational controls for the guard inequalities.
const d=20n,N=(r,a,b,o,c,e)=>d*(a*b+c*e)+r*a*c+r*b*e-(r*r-d*d)*o,D=(r,a,e)=>d*(r*r+a*a+e*e-d*d)+2n*r*a*e;
let tri=0,guards=0,flat=0;for(let x=25n;x<=100n;x++)for(let y=21n;y<=100n;y++){let n=N(x,x,y,y,y,x);ok(4n*n*n<3n*D(x,x,x)*D(x,y,y),"high triangle cos² <3/4");tri++}
for(let z=61n;z<=100n;z++)for(let a of [21n,25n])for(let b of [21n,25n])for(let o of [21n,25n])for(let c of [21n,25n])for(let e of [21n,25n]){let n=N(z,a,b,o,c,e);ok(n<0n||1024n*n*n<81n*D(z,a,e)*D(z,b,c),"guard cos <9/32");guards++}
ok(5n*64n>17n*17n,"9/32<cos72deg");for(let r=21n;r<=60n;r++)for(let o=21n;o<=60n;o++)for(let a of [21n,100n])for(let b of [21n,100n])for(let c of [21n,100n])for(let e of [21n,100n]){let n=N(r,a,b,o,c,e);ok(n>=0n||n*n<D(r,a,e)*D(r,b,c),"short pair no selected pi");flat++;}
console.log(JSON.stringify({single:{deg:single.deg,wind:single.wind},mixed:{deg:mixed.deg,wind:mixed.wind},cases,tets,example,tri,guards,flat}));
