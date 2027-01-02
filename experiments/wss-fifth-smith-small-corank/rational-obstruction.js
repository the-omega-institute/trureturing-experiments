// Exact fixed auxiliary-prime nonzero witness for fourth Smith residue coefficient.
const q=1000003,md=x=>(x%q+q)%q;
for(let k=2;k*k<=q;k++)if(q%k===0)throw Error('not prime');
function inv(x){let a=md(x),b=q,u=1,v=0;if(!a)throw Error('inv0');while(b){let k=Math.floor(a/b);[a,b]=[b,a-k*b];[u,v]=[v,u-k*v]}if(a!==1)throw Error('gcd');return md(u)}
const iv=Array.from({length:10000},(_,i)=>i?inv(i):0);
function nz(x){if(!Number.isInteger(x)||!x||Math.abs(x)>=iv.length)throw Error('denominator');return x>0?iv[x]:-iv[-x]}
function rr(A,n){let r=0,piv=[];for(let j=0;j<n&&r<A.length;j++){let k=A.findIndex((a,k)=>k>=r&&a[j]);if(k<0)continue;[A[k],A[r]]=[A[r],A[k]];let v=inv(A[r][j]);for(let l=j;l<A[r].length;l++)A[r][l]=md(A[r][l]*v);for(let i=0;i<A.length;i++)if(i!==r){let v=A[i][j];if(v)for(let l=j;l<A[i].length;l++)A[i][l]=md(A[i][l]-v*A[r][l])}piv.push(j);r++}return piv}
function pole(k,i,e){let U=0,W=0;for(let [d,h,sg] of [[3,e?2:1,1],[5,e?4:1,-1]])for(let l=1;l<d*k;l++)if((l-d*i-h)%(2*d)===0||(l-d*i+h)%(2*d)===0){let a=md(d*nz(l));U=md(U+sg*a);W=md(W+sg*a*a)}return [U,W]}
let panels=0,oldRank=0,zeroRank=0,oldKernel=0,zeroSolve=0;
for(let k=0;k<=20;k++)for(let S of [3,13]){
 let R=16*k+S;if(R<8||R>328)continue; // r=R/8 inside every active half-integer interval
 let I=[0];for(let i=1;i<=82;i++)if(8*i<((i+1)%2?2*R:R))I.push(i,-i);I.sort((a,b)=>a-b);
 let u=[],w=[];for(let i of I){let [U,W]=pole(Math.abs(i),i,1);u.push(U);w.push(md(Math.sign(i)*W))}
 let H=I.map((i,k)=>I.map((j,l)=>i===j?w[k]:md((u[k]-u[l])*nz(j-i))));
 let E=H.map(a=>a.slice()),piv=rr(E,I.length);if(piv.length!==I.length-1)throw Error('rank');oldRank+=piv.length;
 let j=I.findIndex((_,j)=>!piv.includes(j)),z=I.map((_,k)=>k===j?1:0);for(let l=0;l<piv.length;l++)z[piv[l]]=md(-E[l][j]);
 for(let row of H){if(row.reduce((a,x,i)=>md(a+x*z[i]),0))throw Error('kernel');oldKernel++}
 if(z.some((v,i)=>v!==z[I.indexOf(-I[i])]))throw Error('reversal');
 let M=z.reduce((a,x)=>md(a+x),0),N=z.reduce((a,x,i)=>md(a+x*u[i]),0),Dm=z.reduce((a,x,k)=>md(a+md(I[k]*I[k]*x)*md(M*u[k]-N)),0);
 if(!M)throw Error('M zero panel '+R); if(!md(Dm+md(8*nz(225))*md(M*M)))throw Error('orbit residue zero '+R); let J=[];for(let i=1;i<=82;i++)if(8*i<(i%2?2*R:R))J.push(i);
 let u0=[],w0=[];for(let i of J){let [U,W]=pole(i,i,0);u0.push(U);w0.push(W)}
 let v=u0.map(x=>md(N-M*x)),A=J.map((i,k)=>J.map((j,l)=>i===j?md(w0[k]*nz(2*i)):md((u0[k]-u0[l])*nz(j*j-i*i))));
 let E0=A.map((row,i)=>[...row,v[i]]),piv0=rr(E0,J.length);if(piv0.length!==J.length)throw Error('zero rank');zeroRank+=piv0.length;
 let x=E0.map(row=>row[J.length]);for(let i=0;i<J.length;i++){if(A[i].reduce((a,b,j)=>md(a+b*x[j]),0)!==v[i])throw Error('zero solve');zeroSolve++}
 let corr=x.reduce((a,b,i)=>md(a+b*v[i]),0),mu=md(Dm+md(2*nz(15))*md(M*M)-corr);
 if(!mu)throw Error('fourth coefficient');panels++;
}
if(panels!==40)throw Error('coverage');
console.log('PASS all 40 M and orbit residues nonzero and previous fourth controls',JSON.stringify({panels,oldRank,zeroRank,oldKernel,zeroSolve,q}));
