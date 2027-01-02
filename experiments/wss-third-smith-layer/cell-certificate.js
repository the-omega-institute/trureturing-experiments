// Exact finite all-cell witness for nonzero residual coefficients in shape1 w_o>1/2.
// Modular rank and nonzero tests lift to rational values via explicit unit pivots;
// zero bands have separate exact rational proof.
const q=1000003,md=x=>(x%q+q)%q;
for(let k=2;k*k<=q;k++)if(q%k===0)throw Error('not prime');
function inv(x){let a=md(x),b=q,u=1,v=0;if(!a)throw Error('inv0');
 while(b){let k=Math.floor(a/b);[a,b]=[b,a-k*b];[u,v]=[v,u-k*v]}if(a!==1)throw Error('gcd');return md(u)}
const iv=Array.from({length:1000},(_,i)=>i?inv(i):0);
function rref(A,n){let r=0,piv=[];for(let j=0;j<n&&r<A.length;j++){
 let k=A.findIndex((a,k)=>k>=r&&a[j]);if(k<0)continue;[A[k],A[r]]=[A[r],A[k]];
 let v=inv(A[r][j]);for(let l=j;l<A[r].length;l++)A[r][l]=md(A[r][l]*v);
 for(let i=0;i<A.length;i++)if(i!==r){let v=A[i][j];if(v)for(let l=j;l<A[i].length;l++)A[i][l]=md(A[i][l]-v*A[r][l])}
 piv.push(j);r++}return piv}
function block(R,T){let I=[];for(let i=-83;i<=82;i++)if(4*Math.abs(i*120+T)<((i+1)%2?2*R:R))I.push(i);
 let u=[],w=[];for(let i of I){let k=Math.abs(i*120+T),U=0,W=0;
 for(let [d,h,sg] of [[3,2,1],[5,4,-1]])for(let l=1;l*120<d*k;l++)
 if((l-d*i-h)%(2*d)===0||(l-d*i+h)%(2*d)===0){let a=md(d*iv[l]);U=md(U+sg*a);W=md(W+sg*a*a)}
 u.push(U);w.push(md(Math.sign(i*120+T)*W))}
 let H=I.map((i,k)=>I.map((j,l)=>i===j?w[k]:md((u[k]-u[l])*(j>i?iv[j-i]:-iv[i-j]))));return {I,u,w,H}}
const dist=(x,e)=>Math.min(...Array.from({length:90},(_,k)=>Math.abs(x-(2*k+e)*480)));
const moments=new Map(), vals=new Map();let zero=0,nonzero=0,subcells=0;
const edges=[0,24,30,40,48,60,72,80,90,96,120];
for(let z=0;z<edges.length-1;z++){let T=(edges[z]+edges[z+1])/2;
 let cuts=new Set(Array.from({length:161},(_,i)=>480+120*i));
 for(let i=-83;i<=82;i++){let v=4*Math.abs(i*120+T)/((i+1)%2?2:1);if(v>480&&v<19680)cuts.add(v)}
 cuts=[...cuts].sort((a,b)=>a-b);
 for(let k=0;k+1<cuts.length;k++){let R=(cuts[k]+cuts[k+1])/2;subcells++;
 let wo=Math.min(320,dist(R,1),dist(2*R,0)),we=Math.min(96,dist(R,0),dist(2*R,1));
 if(wo<=240||4*T<wo||4*(120-T)<we)continue;
 let rk=Math.floor(R/240), old=block(R,1), sig=[old.I,old.u,old.w].join(';');
 if(!moments.has(rk)){
  let {I,u,H}=old, piv=rref(H.map(row=>row.slice()),I.length);
  if(piv.length!==I.length-1)throw Error('null');let j=I.findIndex((_,j)=>!piv.includes(j)),zz=I.map((_,k)=>k===j?1:0);
  let E=H.map(row=>row.slice()),piv2=rref(E,I.length);
  for(let l=0;l<piv2.length;l++)zz[piv2[l]]=md(-E[l][j]);
  if(H.some(row=>row.reduce((a,v,i)=>md(a+v*zz[i]),0)!==0))throw Error('kernel');
  moments.set(rk,{M:zz.reduce((a,x)=>md(a+x),0),N:zz.reduce((a,x,i)=>md(a+x*u[i]),0),sig,oldI:I})
 }
 let {M,N,sig:oldSig,oldI}=moments.get(rk);if(sig!==oldSig)throw Error('common block');
 let {I,u,w,H}=block(R,T), G=T>80&&T<96?1:0,key=[rk,G,I,u,w].join(";"),val=vals.get(key);
 if(val===undefined){let v=u.map(x=>md(N-M*x));for(let i=0;i<H.length;i++)H[i].push(v[i]);let piv=rref(H,I.length);
 if(piv.length!==I.length)throw Error('unsafe rank');
 val=md(G*M*M-H.reduce((a,row,i)=>md(a+row[I.length]*v[i]),0));vals.set(key,val)}
 if(T<80){
  if(val!==0||oldI.filter(i=>!I.includes(i)).length+I.filter(i=>!oldI.includes(i)).length!==1)throw Error('zero band');
  zero++
 }else{if(val===0)throw Error('nonzero weight');nonzero++}
 }}
if(zero!==160||nonzero!==240||vals.size!==240||moments.size!==40)throw Error('coverage');
console.log('PASS',JSON.stringify({subcells,zero,nonzero,uniqueResiduePatterns:vals.size,momentBlocks:moments.size,q}));
