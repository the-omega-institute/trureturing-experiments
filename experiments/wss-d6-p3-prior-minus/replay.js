const mod=(x,n)=>((x%n)+n)%n,ok=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>a.every((x,i)=>x===b[i]);let panels=0,rel=0,assoc=0,tame=0,carry=0,counts=0;let seed=23;const rand=n=>{seed=(seed*48271)%2147483647;return seed%n};
for(let aa of [2,3,4]){let m=3**(aa-1),mu=mod(m/3,3),nP=0,nQ=0;
 for(let[A,D]of [[1,0],[1,1],[1,2],[0,1]])for(let V=0;V<3;V++)for(let W=0;W<3;W++){
  let M=mod(V*A-D,3);if(mod(mu*(A+M)+W*D,3))continue;
  for(let S=0;S<3;S++)for(let Q of [0,1])for(let a=0;a<3;a++)for(let d=0;d<3;d++)for(let k=0;k<3;k++){
   if(A&&a||!A&&d)continue;
   let P=1-Q,psi=P?-1:1,J=mod(-A*Q,3),K=mod(D*P,3),b=mod(k+J+K,3),C0=mod(a*V+S*P-d-2*K-M*Q,3),R=mod(a+J+M*P+C0,3);
   if(mod(V*k+S*Q,3)||mod(W*(k-A*Q),3)||mod(mu*R+W*d-W*D*Q,3)||mod((psi+1)*a,3)||mod((psi+1)*d,3)||mod((psi-1)*b-D*P,3)||mod((psi-1)*k,3)||mod((psi+1)*C0-M*Q,3))continue;
   if(P)nP++;else nQ++;
   function build(Y0,F){
    const idc=Array(5).fill(0),idn=Array(6).fill(0),id=Array(7).fill(0),ce=i=>idc.map((_,j)=>Number(i===j)),c=ce(0),u=ce(1),v=ce(2),z=ce(3),r=ce(4);
    function cm(g,h){let l=g[0]+h[0],i=g[1]+h[1],j=g[2]+h[2],lc=Math.floor(l/3),ic=Math.floor(i/3),jc=Math.floor(j/3);return[mod(l,3),mod(i,3),mod(j,3),mod(g[3]+h[3]+M*lc,3),mod(g[4]+h[4]-J*g[1]*h[0]-K*g[2]*h[0]+C0*lc+M*P*ic+M*Q*jc,3)]}
    const cp=(g,n)=>{let r=idc;for(let i=0;i<n;i++)r=cm(r,g);return r},map=(ims,g)=>ims.reduce((x,y,i)=>cm(x,cp(y,g[i])),idc);
    const al=[cm(u,c),cm(cm(cp(z,A),cp(r,a)),u),cm(cp(r,b),v),cm(cp(r,P),z),r],be=[cm(v,c),cm(cp(r,k),u),cm(cm(cp(z,D),cp(r,d)),v),cm(cp(r,Q),z),r];
    let ac=[Array.from({length:5},(_,i)=>ce(i))],bc=[ac[0]],pref=[idc];for(let i=0;i<m;i++){pref.push(cm(ac[i][0],pref[i]));ac.push(ac[i].map(g=>map(al,g)));if(i<3)bc.push(bc[i].map(g=>map(be,g)))}
    let yc=cm(cm(cp(u,V),cp(z,S)),cp(r,Y0)),xc=cm(cm(cp(v,W),cp(z,mod(-W*D,3))),cp(r,F));
    const nm=(g,h)=>{let j=g[5]+h[5],x=cm(cm(g.slice(0,5),map(bc[g[5]],h.slice(0,5))),cp(yc,Math.floor(j/3)));return [...x,mod(j,3)]}
    const np=(g,n)=>{let x=idn;for(let i=0;i<n;i++)x=nm(x,g);return x};
    const act=(g,i)=>nm([...map(ac[i],g.slice(0,5)),0],np([...pref[i],1],g[5]));
    const mul=(g,h)=>{let i=g[6]+h[6],x=nm(g.slice(0,6),act(h.slice(0,6),g[6]));x=nm(x,[...cp(xc,Math.floor(i/m)),0]);return [...x,mod(i,m)]};
    const gp=(g,n)=>{let x=id;for(;n;n=Math.floor(n/2),g=mul(g,g))if(n%2)x=mul(x,g);return x},inv=g=>gp(g,m*3**6-1),comm=(g,h)=>mul(mul(mul(g,h),inv(g)),inv(h));return{mul,gp,inv,comm,id}
   }
   for(let par=0;par<3;par++){
    let Y0=P?par:mod(V*(k+A),3),F=P?mod(W*(D-d),3):par,base=build(P?0:Y0,F),{mul,gp,inv,comm,id}=build(Y0,F);panels++;
    const e=i=>id.map((_,j)=>Number(i===j)),C=e(0),U=e(1),Vv=e(2),Z=e(3),Rr=e(4),Y=e(5),X=e(6);
    for(let[g,h,z]of [[X,Y,C],[X,C,U],[Y,C,Vv],[X,U,mul(gp(Z,A),gp(Rr,a))],[X,Vv,gp(Rr,b)],[Y,U,gp(Rr,k)],[Y,Vv,mul(gp(Z,D),gp(Rr,d))],[X,Z,gp(Rr,P)],[Y,Z,gp(Rr,Q)],[C,U,gp(Rr,J)],[C,Vv,gp(Rr,K)]]){ok(eq(comm(g,h),z),"comm");rel++}
    ok(eq(gp(C,3),mul(gp(Z,M),gp(Rr,C0)))&&eq(gp(Y,3),mul(mul(gp(U,V),gp(Z,S)),gp(Rr,Y0)))&&eq(gp(X,m),mul(mul(gp(Vv,W),gp(Z,mod(-W*D,3))),gp(Rr,F))),"powers");rel+=3;
    let c1=comm(X,inv(Y)),u1=comm(X,c1),v1=comm(inv(Y),c1),z1=A?comm(X,u1):comm(inv(Y),v1),r1=P?comm(X,z1):comm(inv(Y),z1);ok(eq(r1,gp(Rr,mod(psi,3))),"top tame");rel++;
    const tau=g=>[c1,u1,v1,z1,r1,inv(Y),X].reduce((x,y,i)=>mul(x,gp(y,g[i])),id);
    const pt=()=>[rand(3),rand(3),rand(3),rand(3),rand(3),rand(3),rand(m)];
    for(let j=0;j<4;j++){let g=pt(),h=pt(),kk=pt(),vv=mul(g,h),v0=base.mul(g,h);ok(eq(mul(vv,kk),mul(g,mul(h,kk))),"assoc");assoc++;ok(eq(tau(vv),mul(tau(g),tau(h)))&&eq(tau(tau(g)),g),"tame");tame+=2;if(P){ok(vv.every((x,i)=>i===4||x===v0[i])&&mod(vv[4]-v0[4],3)===mod(Y0*Math.floor((g[5]+h[5])/3),3),"carry");carry++}}
   }
  }
 }
 ok(nP*27===(aa===2?972:3402),"P count");ok(nQ*81===(aa===2?1458:3402),"Q count");counts+=2;
}
console.log(JSON.stringify({status:"PASS",panels,rel,assoc,tame,carry,counts}));
