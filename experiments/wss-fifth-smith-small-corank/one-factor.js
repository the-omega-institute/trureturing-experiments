// Exact fixed auxiliary-prime nonzero witness for fourth Smith residue coefficient.
const q=1000003,md=x=>(x%q+q)%q;
for(let k=2;k*k<=q;k++)if(q%k===0)throw Error('not prime');
function inv(x){let a=md(x),b=q,u=1,v=0;if(!a)throw Error('inv0');while(b){let k=Math.floor(a/b);[a,b]=[b,a-k*b];[u,v]=[v,u-k*v]}if(a!==1)throw Error('gcd');return md(u)}
const iv=Array.from({length:10000},(_,i)=>i?inv(i):0);
function nz(x){if(!Number.isInteger(x)||!x||Math.abs(x)>=iv.length)throw Error('denominator');return x>0?iv[x]:-iv[-x]}
function rr(A,n){let r=0,piv=[];for(let j=0;j<n&&r<A.length;j++){let k=A.findIndex((a,k)=>k>=r&&a[j]);if(k<0)continue;[A[k],A[r]]=[A[r],A[k]];let v=inv(A[r][j]);for(let l=j;l<A[r].length;l++)A[r][l]=md(A[r][l]*v);for(let i=0;i<A.length;i++)if(i!==r){let v=A[i][j];if(v)for(let l=j;l<A[i].length;l++)A[i][l]=md(A[i][l]-v*A[r][l])}piv.push(j);r++}return piv}
function pole(k,i,e){let U=0,W=0;for(let [d,h,sg] of [[3,e?2:1,1],[5,e?4:1,-1]])for(let l=1;l<d*k;l++)if((l-d*i-h)%(2*d)===0||(l-d*i+h)%(2*d)===0){let a=md(d*nz(l));U=md(U+sg*a);W=md(W+sg*a*a)}return [U,W]}

const S=2400, a=md(2*nz(3)),delta=nz(3);
function block(r,t){let I=[],u=[],w=[];for(let i=-83;i<=82;i++){let x=Math.abs(i*S+t);if(x>(i%2?r:2*r))continue;
 let U=0,W=0;for(let [d,h,sg] of [[3,2,1],[5,4,-1]])for(let l=1;l*S<d*x;l++)if((l-d*i-h)%(2*d)===0||(l-d*i+h)%(2*d)===0){let y=md(d*nz(l));U=md(U+sg*y);W=md(W+sg*y*y)}
 I.push(i);u.push(U);w.push(md(Math.sign(i*S+t)*W))}
 return {I,u,H:I.map((i,k)=>I.map((j,l)=>i===j?w[k]:md((u[k]-u[l])*nz(j-i))))}
}
const dot=(x,y)=>x.reduce((s,v,j)=>md(s+v*y[j]),0),mat=(H,x)=>H.map(r=>dot(r,x)),eq=(a,b,msg)=>{if(md(a-b))throw Error(msg+' '+a+' '+b)},arr=(x,y,msg)=>{if(x.length!==y.length)throw Error(msg);x.forEach((v,i)=>eq(v,y[i],msg))},solve=(H,x)=>{let E=H.map((r,i)=>[...r,x[i]]),p=rr(E,H.length);if(p.length!==H.length)throw Error('rank');return E.map(r=>r[H.length])};
let panels=0,rankOne=0,contacts=0,energies=0,sherman=0,zeroWeight=0;
for(let k=0;k<=20;k++)for(let cuts of [[S/4,S/3,2*S/5,S/2],[3*S/2,8*S/5,5*S/3,7*S/4]])for(let c=0;c<cuts.length-1;c++){
 let s=(cuts[c]+cuts[c+1])/2,r=2*k*S+s;if(r<S||r>41*S)continue;
 let t1=s<S/2?1*S-s:s-S,t2=s<S/2?2*s:4*S-2*s;
 let lo=Math.min(t1,t2),hi=Math.max(t1,t2),O=block(r,1),L=block(r,(lo+2*S/3)/2),H=block(r,(2*S/3+Math.min(4*S/5,hi))/2);
 if(L.I.join()!=H.I.join())throw Error('different high membership');
 let diff=O.I.filter(i=>!L.I.includes(i)).concat(L.I.filter(i=>!O.I.includes(i)));if(diff.length!==1)throw Error('one change');let j0=diff[0];
 let E=O.H.map(r=>r.slice()),piv=rr(E,O.I.length);if(piv.length!==O.I.length-1)throw Error('kernel rank');let j=O.I.findIndex((_,i)=>!piv.includes(i)),z=O.I.map((_,i)=>i===j?1:0);piv.forEach((i,l)=>z[i]=md(-E[l][j]));arr(mat(O.H,z),z.map(()=>0),'kernel');
 let M=z.reduce((s,v)=>md(s+v),0),N=dot(z,O.u),D=dot(z,O.I.map((i,j)=>md(i*i*md(M*O.u[j]-N))));
 let qv=L.I.map(i=>inv(md(i+a))),x0=L.I.map(i=>md((j0-i)*(z[O.I.indexOf(i)]||0))),xw=L.I.map(i=>md((j0*j0+j0-i*i-i)*(z[O.I.indexOf(i)]||0))),v0=L.u.map(u=>md(N-M*u)),w0=v0.map((v,j)=>md((L.I[j]+1)*v)),v=H.u.map(u=>md(N-M*u)),w=v.map((v,j)=>md((H.I[j]+1)*v+M));
 for(let i=0;i<H.I.length;i++){eq(H.u[i]-L.u[i],qv[i],'pole');for(let j=0;j<H.I.length;j++){eq(H.H[i][j]-L.H[i][j],md(qv[i]*qv[j]),'rank1');rankOne++}}
 arr(mat(L.H,x0),v0,'contact0');arr(mat(L.H,xw),w0,'contact1');contacts+=2*L.I.length;
 eq(dot(v0,x0),0,'energy0');eq(dot(v0,xw),D,'energy01');eq(dot(w0,xw),2*D,'energy1');energies+=3;
 let t=md(j0+a),u=md(j0+delta),zq=dot(z,O.I.map(i=>inv(md(i+a)))),s0=dot(qv,solve(L.H,qv)),eta=md(md(md(t*t)*md(zq*zq))*inv(1+s0));
 if(!eta)throw Error('eta');
 let vi=solve(H.H,v),wi=solve(H.H,w),vv=dot(v,vi),vw=dot(w,vi),ww=dot(w,wi);
 eq(vv,md(M*M)-eta,'vv');eq(vw,D+md(delta*md(M*M))-md(u*eta),'vw');eq(ww,2*D+md(md(delta*delta)*md(M*M))-md(md(u*u)*eta),'ww');sherman+=3;
 let Lam=md(4*D+md(4*nz(3))*md(M*M)-4*vw);eq(Lam,md(4*u*eta),'Lambda');eq(16*D+md(8*nz(9))*md(M*M)-8*ww-md(md(Lam*Lam)*inv(2*eta)),0,'fifth weight');zeroWeight++;panels++;
}
if(panels!==120)throw Error('coverage');console.log('PASS',{panels,rankOne,contacts,energies,sherman,zeroWeight,q});
