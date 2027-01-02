function mod(a,p){return ((a%p)+p)%p}function inv(a,p){let x=mod(a,p),b=p,s=1,t=0;while(b){let q=Math.floor(x/b);[x,b]=[b,x-q*b];[s,t]=[t,s-q*t]}if(x!==1)throw Error('unit '+a);return mod(s,p)}
function rr(A,p){A=A.map(x=>x.map(v=>mod(v,p)));let r=0,J=[];for(let j=0;j<A[0].length;j++){let k=A.findIndex((x,i)=>i>=r&&x[j]);if(k<0)continue;[A[k],A[r]]=[A[r],A[k]];let d=inv(A[r][j],p);A[r]=A[r].map(x=>x*d%p);for(let i=0;i<A.length;i++)if(i!==r){let t=A[i][j];A[i]=A[i].map((v,l)=>mod(v-t*A[r][l],p))}J.push(j);r++;if(r===A.length)break}return [A,J]}
function ker(A,p){let [R,J]=rr(A,p);let n=A[0].length,V=[];for(let j=0;j<n;j++)if(!J.includes(j)){let x=Array(n).fill(0);x[j]=1;J.forEach((i,k)=>x[i]=mod(-R[k][j],p));V.push(x)}return V}
function solve(A,v,p){let [R,J]=rr(A.map((r,i)=>r.concat(v[i])),p);if(J.length!==A.length||J.at(-1)===A.length)throw Error('singular');return R.map(r=>r.at(-1))}
function inner(a,b,p){return mod(a.reduce((s,x,i)=>s+x*b[i],0),p)}
function block(p,L,b){let I=[];for(let i=-20;i<=20;i++){let x=Math.abs(b+i*p);if(x>0&&x<=(x%2?4*L/3:2*L/3))I.push(i)}let u=[],w=[];for(let i of I){let x=Math.abs(b+i*p),U=0,W=0;for(let [d,h,sg] of [[3,2,1],[5,4,-1]])for(let z=1;z*p<d*x;z++)if(mod(z-d*i-h,2*d)===0||mod(z-d*i+h,2*d)===0){let q=d*inv(z,p)%p;U+=sg*q;W+=sg*q*q}u.push(mod(U,p));w.push(mod((b+i*p>0?1:-1)*W,p))}let H=I.map((i,k)=>I.map((j,l)=>i===j?w[k]:mod((u[k]-u[l])*inv(j-i,p),p)));return {I,u,H}}
let controls=0,panels=0,fail=[],moments=0,entries=0,kernel=0;
for(let p of [101,103,109])for(let r0 of [1.51,1.54,1.58,1.62,1.69,1.73,2.27,2.31]){
 let L=3*Math.round(r0*p/2),r=2*L/3/p+.01/p,dist=(x,e)=>Math.min(...Array.from({length:32},(_,i)=>Math.abs(x-(2*i-4+e))));
 let wo=Math.min(2/3,dist(r,1),dist(2*r,0)),we=Math.min(1/5,dist(r,0),dist(2*r,1)),T=[],G=[],E=[];
 for(let b=1;b<p;b+=2){if(b<p*wo)T.push(b);if(3*b>2*p){G.push(b);if(p-b<p*we)E.push(b)}}
 let O=block(p,L,T[0]),z=ker(O.H,p)[0],M=mod(z.reduce((a,b)=>a+b),p),N=inner(z,O.u,p),D=inner(z,O.I.map((i,j)=>mod(i*i*(M*O.u[j]-N),p)),p);
 let K=G.concat(0).map(b=>T.map(a=>inv(b*b-a*a,p))),V=ker(K,p),l=2;while(5*l<p)l+=2;
 let coeff=8*inv(225,p)%p,aa=[0],bb=[mod(coeff*3*(inv(l-1,p)**4%p+inv(l-1,p)**4%p),p)]; // B(1)=coef/2*6*2/(l-1)^4
 let pw=(v,k)=>{let a=1;while(k--)a=a*v%p;return a};
 bb[0]=mod(coeff*6*pw(inv(l-1,p),4),p);
 for(let a=1;3*(a+2)<2*p;a+=2){let u=inv(l-2-a,p),v=inv(l+a,p);aa.push(mod(aa.at(-1)-2*coeff*(pw(u,3)-pw(v,3)),p));bb.push(mod(bb.at(-1)+6*coeff*(pw(u,4)+pw(v,4)),p))}
 let h3=[0],h4=[0];for(let j=1;j<p;j++){h3.push(mod(h3.at(-1)+pw(inv(j,p),3),p));h4.push(mod(h4.at(-1)+pw(inv(j,p),4),p))}
 let wG=G.map(b=>{let g=5*b<4*p?1:0;if(E.includes(b))return mod(16*D,p)*pw(b,3)%p;
 let A=block(p,L,b),v=A.u.map(x=>mod(N-M*x,p)),w=v.map((x,j)=>mod((A.I[j]+1)*x+g*M,p)),x=solve(A.H,v,p),y=solve(A.H,w,p),eta=mod(g*M*M-inner(v,x,p),p),
 Lam=mod(4*D+mod(4*g*M*M*inv(3,p),p)+mod(8*(1-g)*M*M*inv(15,p),p)-4*inner(w,x,p),p);
 return mod(pw(b,3)*mod(16*D+mod(8*g*M*M*inv(9,p),p)-8*inner(w,y,p)-mod(Lam*Lam*inv(2*eta,p),p),p),p)});
 function Q(v){let h=T.map((a,i)=>mod(v[i]*inv(2*a,p)+T.reduce((s,b,j)=>s+(i===j?0:mod(2*a*v[j]*inv(a*a-b*b,p),p)),0),p));let f=0;
 for(let i=0;i<T.length;i++){let a=T[i],n=(p+a-2)/2,j=(a-1)/2,A=mod(v[i]*v[i]*inv(2*a,p),p),B=mod(v[i]*h[i]*inv(a,p)-v[i]*v[i]*inv(2*a*a,p),p);
 let P=mod(-3*inv(4,p)*h4[n]-6*pw(inv(a,p),4),p),R=mod(inv(2,p)*h3[n]+2*pw(inv(a,p),3),p);
 f+=A*mod(-D*P+M*M*bb[j],p)+B*mod(-D*R-M*M*aa[j],p)}
 for(let i=0;i<G.length;i++){let b=G[i],k=mod(-T.reduce((s,a,j)=>s+v[j]*pw(inv(b*b-a*a,p),2),0),p);f+=wG[i]*k*k}
 return mod(f,p)}
 let d=V.length, Zs=G.concat(0).map(x=>x*x%p),Ds=T.map(x=>x*x%p), prod=xs=>xs.reduce((q,x)=>q*mod(x,p)%p,1),kappa=Ds.map((x,i)=>prod(Zs.map(y=>x-y))*inv(prod(Ds.filter((_,j)=>i!==j).map(y=>x-y)),p)%p);
 let mono=Array.from({length:d},(_,i)=>Ds.map((x,j)=>kappa[j]*pw(x,i)%p));
 for(let v of mono)for(let row of K){if(inner(row,v,p)!==0)throw Error("Cauchy");kernel++}
 if(rr(mono,p)[1].length!==d)throw Error("monomial rank");
 let alpha=[],beta=[],gamma=[];
 for(let i=0;i<T.length;i++){let a=T[i],x=Ds[i],n=(p+a-2)/2,j=(a-1)/2;
 let deriv=mod(Zs.reduce((s,y)=>s+inv(x-y,p),0)-Ds.reduce((s,y,l)=>s+(i===l?0:inv(x-y,p)),0),p);
 let P=mod(-3*inv(4,p)*h4[n]-6*pw(inv(a,p),4),p),R=mod(inv(2,p)*h3[n]+2*pw(inv(a,p),3),p),U=mod(-D*P+M*M*bb[j],p),Vv=mod(-D*R-M*M*aa[j],p),kk=pw(kappa[i],2);
 alpha.push(mod(kk*mod(U*inv(2*a,p)+2*Vv*deriv,p),p));beta.push(mod(kk*Vv,p))}
 for(let i=0;i<G.length;i++){let x=Zs[i],k=prod(Zs.filter((_,j)=>i!==j).map(y=>x-y))*inv(prod(Ds.map(y=>x-y)),p)%p;gamma.push(wG[i]*pw(k,2)%p)}
 let mm=Array.from({length:2*d-1},(_,k)=>mod(Ds.reduce((s,x,i)=>s+alpha[i]*pw(x,k)+(k?beta[i]*k*pw(x,k-1):0),0)+G.reduce((s,b,i)=>s+gamma[i]*pw(b*b%p,k),0),p));moments+=mm.length;
 let diag=mono.map(v=>Q(v)),mat=mono.map((v,i)=>mono.map((w,j)=>{let x=i===j?diag[i]:mod((Q(v.map((a,k)=>mod(a+w[k],p)))-diag[i]-diag[j])*inv(2,p),p);if(x!==mm[i+j])throw Error("Hankel "+[p,L,i,j,x,mm[i+j]]);entries++;return x}));
 let rank=rr(mat,p)[1].length;panels++;controls+=d;if(rank!==d)fail.push([p,L,d,rank]);
}
if(fail.length)throw Error(JSON.stringify(fail));
text({panels,controls,moments,entries,kernel,fail});
