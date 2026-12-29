// Exact brute-force control and integer witness construction. Run with Node.js.
console.log(JSON.stringify((()=>{
const bits=(m,n)=>Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1);
const orders=(a)=>a.length?a.flatMap((x,i)=>orders(a.filter((_,j)=>j!==i)).map(t=>[x,...t])):[[]];
const arr=(n)=>Array.from({length:n},(_,i)=>i);
function predicted(n,neigh,S,T){
 const C=neigh.map(x=>x&S), req=[...C];
 for(let i of bits(T,C.length))if(C[i])for(let B of C)if((B&C[i])===C[i])req.push(B&~C[i]);
 return orders(bits(S,n)).find(p=>req.every(x=>{let y=p.map(xi=>Boolean(x>>xi&1)), l=y.indexOf(true),r=y.lastIndexOf(true);return l<0||y.slice(l,r+1).every(Boolean)}));
}
function axes(n,neigh,S,p){
 const m=neigh.length,L=m+2,C=neigh.map(x=>x&S),bounds=C.map(x=>{let is=p.flatMap((j,i)=>x>>j&1?[i+1]:[]);return [is[0],is.at(-1)]});
 let X=arr(m).filter(b=>C[b]).sort((a,b)=>bounds[a][1]-bounds[b][1]||bounds[a][0]-bounds[b][0]||a-b);
 let Y=arr(m).filter(b=>C[b]).sort((a,b)=>bounds[b][0]-bounds[a][0]||bounds[b][1]-bounds[a][1]||b-a);
 let empty=arr(m).filter(b=>!C[b]);
 let pos=arr(n).map(v=>{let i=p.indexOf(v);return i<0?[-L*(n+m+2)-v,-L*(n+m+2)-v]:[L*(i+1),-L*(i+1)]});
 for(let b=0;b<m;b++){let [l,r]=bounds[b];let j=empty.indexOf(b);
 pos.push(j>=0?[-L*(m+1)+j,L*(p.length+m+1)-j]:[L*r+1+X.indexOf(b),-L*l+1+Y.indexOf(b)]);
 }
 return pos;
}
function requested(n,neigh){let m=neigh.length;return arr(n+m).map(v=>v>=n?0:neigh.reduce((a,x,i)=>a|((x>>v&1)<<(n+i)),0))}
function literal(pos,req){return pos.reduce((acc,p,i)=>{let s=0;pos.forEach((q,j)=>{if(i!==j&&p[0]<=q[0]&&p[1]<=q[1])s|=1<<j});return acc|((s===req[i]?1:0)<<i)},0)}
let panels=0, constraints=0, witnesses=0;
for(let n=1;n<=3;n++)for(let m=1;m<=3;m++){
 let N=n+m,F=1<<N;
 const all=orders(arr(N)).map(p=>p.reduceRight(([seen,a],i)=>{a[i]=seen;return [seen|1<<i,a]},[0,[]])[1]);
 for(let k=0;k<(1<<(n*m));k++){
  let neigh=arr(m).map(i=>k>>(i*n)&((1<<n)-1)), req=requested(n,neigh), can=Array(F).fill(false);
  for(let i=0;i<all.length;i++)for(let j=i;j<all.length;j++){
   let mask=0;for(let v=0;v<N;v++)if((all[i][v]&all[j][v])===req[v]) mask|=1<<v;
   can[mask]=true;
  }
  for(let mask=F-1;mask>=0;mask--)if(can[mask])for(let v of bits(mask,N))can[mask^(1<<v)]=true;
  for(let mask=0;mask<F;mask++){
   let S=mask&((1<<n)-1),T=mask>>n,p=predicted(n,neigh,S,T);
   if(Boolean(p)!==can[mask])throw Error(JSON.stringify({n,m,neigh,S,T,p,seen:can[mask]}));
   if(p){let pos=axes(n,neigh,S,p);if(new Set(pos.map(x=>x.join(':'))).size!==N||(literal(pos,req)&mask)!==mask)throw Error('witness');witnesses++}constraints++;
  }panels++;
 }
}
let ex=[3,6,7,2], req=requested(3,ex);
if(predicted(3,ex,7,15)||!predicted(3,ex,7,0)||!predicted(3,ex,0,15))throw Error('2-map example');
return {panels,constraints,witnesses};
})()));
