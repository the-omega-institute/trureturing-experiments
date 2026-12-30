const mod=(x,p)=>((x%p)+p)%p,ok=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>a.every((v,i)=>v===b[i]);let panels=0,rel=0,assoc=0,tame=0,carry=0,census=0;let seed=19;const rand=n=>{seed=(seed*48271)%2147483647;return seed%n};
for(let a of [2,3,4]){let m=3**(a-1),mu=mod(m/3,3),nP=0,nQ=0;
 for(let Q of [0,1])for(let T=0;T<3;T++)for(let A=0;A<3;A++)for(let D=0;D<3;D++){
  let P=1-Q,psi=P?1:-1,K=mod(Q-P,3),M=mod(2*Q-D,3);
  if(mod(T*P,3)||mod(mu*(A+P+2*Q-D)+T*Q,3)||mod((psi+1)*A-P,3)||mod((psi+1)*D,3))continue;
  if(P)nP++;else nQ++;
  function build(S,F){
   const idc=Array(5).fill(0),idn=Array(6).fill(0),id=Array(7).fill(0),ce=i=>idc.map((_,j)=>Number(i===j)),c=ce(0),u=ce(1),v=ce(2),z=ce(3),r=ce(4);
   function cm(g,h){let l=g[0]+h[0];return[mod(l,3),mod(g[1]+h[1],3),mod(g[2]+h[2],3),mod(g[3]+h[3],3),mod(g[4]+h[4]-P*g[1]*h[0]+Q*g[2]*h[0]+M*Math.floor(l/3),3)]}
   const cp=(g,n)=>{let r=idc;for(let i=0;i<n;i++)r=cm(r,g);return r},map=(ims,g)=>ims.reduce((x,y,i)=>cm(x,cp(y,g[i])),idc);
   const al=[cm(u,c),cm(cp(r,A),u),cm(z,v),cm(cp(r,P),z),r],be=[cm(v,c),cm(cm(z,cp(r,K)),u),cm(cp(r,D),v),cm(cp(r,Q),z),r];
   let ac=[Array.from({length:5},(_,i)=>ce(i))],bc=[ac[0]],pref=[idc];for(let i=0;i<m;i++){pref.push(cm(ac[i][0],pref[i]));ac.push(ac[i].map(g=>map(al,g)));if(i<3)bc.push(bc[i].map(g=>map(be,g)))}
   const nm=(g,h)=>{let j=g[5]+h[5],x=cm(cm(g.slice(0,5),map(bc[g[5]],h.slice(0,5))),cp(r,S*Math.floor(j/3)));return [...x,mod(j,3)]}
   const np=(g,n)=>{let x=idn;for(let i=0;i<n;i++)x=nm(x,g);return x};
   const act=(g,i)=>nm([...map(ac[i],g.slice(0,5)),0],np([...pref[i],1],g[5]));
   const mul=(g,h)=>{let i=g[6]+h[6],x=nm(g.slice(0,6),act(h.slice(0,6),g[6]));x=nm(x,[...cp(cm(cp(z,T),cp(r,F)),Math.floor(i/m)),0]);return [...x,mod(i,m)]};
   const gp=(g,n)=>{let x=id;for(;n;n=Math.floor(n/2),g=mul(g,g))if(n%2)x=mul(x,g);return x},inv=g=>gp(g,m*3**6-1),comm=(g,h)=>mul(mul(mul(g,h),inv(g)),inv(h));return{mul,gp,inv,comm,id}
  }
  for(let par=0;par<3;par++){let S=P?0:par,F=P?par:0,base=build(0,F),{mul,gp,inv,comm,id}=build(S,F);panels++;
   const e=i=>id.map((_,j)=>Number(i===j)),C=e(0),U=e(1),V=e(2),Z=e(3),R=e(4),Y=e(5),X=e(6);
   for(let[g,h,z]of [[X,Y,C],[X,C,U],[Y,C,V],[X,U,gp(R,A)],[X,V,Z],[Y,U,mul(Z,gp(R,K))],[Y,V,gp(R,D)],[X,Z,gp(R,P)],[Y,Z,gp(R,Q)],[C,U,gp(R,P)],[C,V,gp(R,mod(-Q,3))]]){ok(eq(comm(g,h),z),"comm");rel++}
   ok(eq(gp(C,3),gp(R,M))&&eq(gp(Y,3),gp(R,S))&&eq(gp(X,m),mul(gp(Z,T),gp(R,F))),"powers");rel+=3;
   let c1=comm(X,inv(Y)),u1=comm(X,c1),v1=comm(inv(Y),c1),z1=comm(X,v1),r1=P?comm(X,z1):comm(inv(Y),z1);ok(eq(r1,gp(R,mod(psi,3))),"top tame");rel++;
   const tau=g=>[c1,u1,v1,z1,r1,inv(Y),X].reduce((x,y,i)=>mul(x,gp(y,g[i])),id);
   const pt=()=>[rand(3),rand(3),rand(3),rand(3),rand(3),rand(3),rand(m)];
   for(let j=0;j<50;j++){let g=pt(),h=pt(),k=pt(),v=mul(g,h),v0=base.mul(g,h);ok(eq(mul(v,k),mul(g,mul(h,k))),"assoc");assoc++;ok(eq(tau(v),mul(tau(g),tau(h)))&&eq(tau(tau(g)),g),"tame");tame+=2;ok(v.every((x,i)=>i===4||x===v0[i])&&mod(v[4]-v0[4],3)===mod(S*Math.floor((g[5]+h[5])/3),3),"carry");carry++}
  }
 }
 ok(nP===1&&nQ===9,"directions");ok(nP*27*3*3+nQ*27*3===972,"count");census++;
}
console.log(JSON.stringify({status:"PASS",panels,rel,assoc,tame,carry,census}));
