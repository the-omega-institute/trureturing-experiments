// Actual signed three-owner chart, determinant and free-face checks.
const ck=(b,m)=>{if(!b)throw Error(m||"assert")};const abs=x=>x<0n?-x:x;function gcd(a,b){return b?gcd(b,a%b):abs(a)}
function det(A,inc){A=A.map(x=>x.slice());let n=A.length,sign=1n;
 for(let k=0;k<inc;k++){let j=k;while(j<n&&!A[k][j])j++;if(j===n)return 0n;
 if(j!==k){for(let i=k;i<n;i++) [A[i][k],A[i][j]]=[A[i][j],A[i][k]];sign=-sign}
 let p=A[k][k];ck(abs(p)===1n,"incidence TU pivot");sign*=p;
 for(let i=k+1;i<n;i++){if(!A[i][k])continue;let z=A[i][k]*p;for(let j=k+1;j<n;j++)A[i][j]-=z*A[k][j];A[i][k]=0n}}
 function rec(k,S){if(k===n)return 1n;let t=0n;for(let j=0;j<S.length;j++){let c=S[j],v=A[k][c];if(v)t+=(j%2?-1n:1n)*v*rec(k+1,S.filter((_,i)=>i!==j))}return t}
 return sign*rec(inc,Array.from({length:n-inc},(_,i)=>inc+i))}
function* combinations(n,k,j=0,a=[]){if(!k){yield a;return}for(let i=j;i<=n-k;i++)yield*combinations(n,k-1,i+1,[...a,i])}
function* residues(ds,i=0,a=[]){if(i===ds.length){yield a;return}for(let u=0;u<ds[i];u++)yield*residues(ds,i+1,[...a,u])}
let patterns=0,panels=0,targets=0,scaleChecks=0;
for(let ds of [[2],[3],[4],[5],[2,2],[2,4],[3,3],[2,2,2]]){
 let q=ds.length,side=[],edges=[],cycles=[],auxV=[];function vertex(s){side.push(s);return side.length-1}
 function edge(u,v,col,type,i=-1,match=0){ck(side[u]!==side[v]);if(side[u]<0)[u,v]=[v,u];edges.push({u,v,col,type,i,match});return edges.length-1}
 for(let i=0;i<q;i++)for(let mode of ["active","aux"]){let d=ds[i],U=Array.from({length:d},()=>vertex(1)),V=Array.from({length:d},()=>vertex(-1)),ids=[];
 for(let k=0;k<d;k++){ids.push(edge(U[k],V[k],mode==="active"?i:-1,mode,i,1));ids.push(edge(U[k],V[(k+1)%d],mode==="aux"&&k===0?i:-1,mode,i,-1))}
 cycles.push({U,V,ids,mode,i});if(mode==="aux")auxV.push(...U,...V)}
 for(let i=1;i<cycles.length;i++)edge(cycles[i-1].U[0],cycles[i].V[0],-1,"bridge");
 for(let v of auxV)edge(v,vertex(-side[v]),-1,"bridge");
 let V=side.length,E=edges.length,r=V-1+q;ck(E-r===q);ck(new Set(edges.map(e=>[e.u,e.v,e.col].join())).size===E);
 let full=[...Array.from({length:V},(_,i)=>edges.map(e=>e.u===i?1n:e.v===i?-1n:0n)),...ds.map((_,i)=>edges.map(e=>e.col===i?1n:0n))];let D=full.filter((_,i)=>i!==V-1);
 let free=edges.map((e,i)=>e.type!=="aux"?i:-1).filter(i=>i>=0),forced=edges.map((e,i)=>e.type==="aux"?i:-1).filter(i=>i>=0);
 let pa=Array.from({length:V},(_,i)=>i);function find(i){while(pa[i]!==i)i=pa[i];return i}
 for(let j of free){let {u,v}=edges[j];pa[find(u)]=find(v)}
 let removed=new Set(pa.map((_,i)=>find(i)));let K=removed.size;ck(K===1+forced.length-q);
 let F=full.filter((_,i)=>i>=V||!removed.has(i)).map(row=>free.map(j=>row[j]));let s=V-K+q;ck(s===free.length&&forced.length-(r-s)===q);
 let P=ds.reduce((p,d)=>p*BigInt(d),1n);ck(abs(det(F,V-K))===P,"free index");
 let mx=0n,g=0n;for(let omit of combinations(E,q)){let S=new Set(omit),sel=edges.map((_,j)=>j).filter(j=>!S.has(j)),a=abs(det(D.map(row=>sel.map(j=>row[j])),V-1));
 let count=Array(q).fill(0),pred=1n;for(let c of cycles){let m=c.ids.filter(j=>S.has(j)).length;if(!m){count[c.i]++;if(c.mode==="active")pred*=BigInt(ds[c.i])}if(m>1)pred=0n}
 if(omit.some(j=>edges[j].type==="bridge")||count.some(k=>k!==1))pred=0n;
 ck(a===pred,"actual minor vs cycle criterion");if(a>mx)mx=a;g=gcd(g,a);panels++}
 ck(mx===P&&g===1n);
 for(let u of residues(ds)){let x=edges.map(e=>e.type==="aux"?0n:e.type==="bridge"?P:P+BigInt(e.match*u[e.i])*(P/BigInt(ds[e.i])));ck(x.every((w,j)=>edges[j].type==="aux"?w===0n:0n<w&&w<2n*P));
 let m=full.map(row=>row.reduce((z,a,j)=>z+a*x[j],0n));ck(m.every(w=>w%P===0n));m=m.map(w=>w/P);ck(m.slice(0,V).every((w,i)=>w*BigInt(side[i])>0n));ck(ds.every((d,i)=>m[V+i]===BigInt(d+u[i])));let def=edges.reduce((w,e,j)=>w+(e.col===-1?x[j]:0n),0n);ck(def>0n&&def%P===0n);
 let order=1n;for(let i=0;i<q;i++){let t=BigInt(ds[i])/gcd(BigInt(ds[i]),BigInt(u[i]));order=order*t/gcd(order,t)}
 for(let m=1n;m<=2n*P;m++){let ok=x.every(w=>m*w%P===0n);ck(ok===(m%order===0n),"actual scale order");scaleChecks++}targets++}
 patterns++}
console.log("PASS",{patterns,panels,targets,scaleChecks});
