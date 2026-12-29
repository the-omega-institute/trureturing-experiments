const ok=(x,m)=>{if(!x)throw Error(m)},mod=(x,n)=>((x%n)+n)%n,b2=n=>n*(n-1)/2,b3=n=>n*(n-1)*(n-2)/6;
const eq=(a,b)=>a.every((x,i)=>x===b[i]);let panels=0,rel=0,assoc=0,tame=0,variation=0,census=0;
let seed=37;const rand=n=>{seed=(seed*48271)%2147483647;return seed%n};
for(const a of [2,3,4]){const m=3**(a-1),mu=mod(m/3,3);let plus=0,minus=0;
for(const [A,B,D,psi] of [[0,1,0,1],[1,0,0,-1],[1,0,1,-1],[1,0,2,-1],[0,0,1,-1]])
for(let V=0;V<3;V++)for(let W=0;W<3;W++){
 if(mod(V*B,3)||mod(W*B,3)||mod(mu*(A*(V+1)-D)+W*D,3))continue;
 if(psi===1)plus++;else minus++;
 const K=mod(V*A-D,3);
 function build(S,t){
  const red=g=>{let[c,u,v,z]=g,f=mod(c,3);return[f,mod(u,3),mod(v,3),mod(z+(c-f)/3*K,3)]},
    add=(g,h)=>red(g.map((x,i)=>x+h[i])),scl=(k,g)=>red(g.map(x=>k*x));
  const al=(g,i)=>{let[c,u,v,z]=g;return red([c,u+i*c,v,z+b2(i)*A*c+i*A*u+i*B*v])};
  const be=(g,j)=>{let[c,u,v,z]=g;return red([c,u,v+j*c,z+b2(j)*D*c+j*B*u+j*D*v])};
  const yc=[0,V,0,S],xc=[0,0,W,t];
  function nm(g,h){let j=g[4]+h[4],r=add(add(g.slice(0,4),be(h.slice(0,4),g[4])),scl(Math.floor(j/3),yc));return [...r,mod(j,3)]}
  function act(g,i){let r=al(g.slice(0,4),i),pref=red([i,b2(i),0,b3(i)*A]);for(let j=0;j<g[4];j++)r=add(r,be(pref,j));return [...r,g[4]]}
  function mul(g,h){let i=g[5]+h[5],r=nm(g.slice(0,5),act(h.slice(0,5),g[5]));r=nm(r,[...scl(Math.floor(i/m),xc),0]);return [...r,mod(i,m)]}
  const id=Array(6).fill(0),gp=(g,n)=>{let r=id;for(;n;n=Math.floor(n/2),g=mul(g,g))if(n%2)r=mul(r,g);return r};
  const inv=g=>gp(g,m*3**5-1),comm=(g,h)=>mul(mul(mul(g,h),inv(g)),inv(h));
  return {id,mul,gp,inv,comm,red}
 }
 for(let par=0;par<3;par++){
  const S=psi===1?0:par,t=psi===1?par:mod(-W*D,3),{id,mul,gp,inv,comm,red}=build(S,t),base=build(0,psi===1?t:mod(-W*D,3));
  panels++;let C=[1,0,0,0,0,0],U=[0,1,0,0,0,0],Vv=[0,0,1,0,0,0],Z=[0,0,0,1,0,0],Y=[0,0,0,0,1,0],X=[0,0,0,0,0,1];
  for(const [g,h,c]of [[X,Y,C],[X,C,U],[Y,C,Vv],[X,U,gp(Z,A)],[Y,U,gp(Z,B)],[X,Vv,gp(Z,B)],[Y,Vv,gp(Z,D)],[C,U,id],[C,Vv,id],[U,Vv,id]]){ok(eq(comm(g,h),c),"comm");rel++}
  ok(eq(gp(Y,3),[0,V,0,S,0,0]),"y power");ok(eq(gp(X,m),[0,0,W,t,0,0]),"x power");ok(eq(gp(C,3),gp(Z,K)),"c power");rel+=3;
  const tC=comm(X,inv(Y)),tU=comm(X,tC),tV=comm(inv(Y),tC),tZ=gp(Z,mod(psi,3));
  const tau=g=>{let r=id;for(const [i,h]of [tC,tU,tV,tZ,inv(Y),X].entries())r=mul(r,gp(h,g[i]));return r};
  const pt=()=>[rand(3),rand(3),rand(3),rand(3),rand(3),rand(m)];
  for(let k=0;k<100;k++){let g=pt(),h=pt(),j=pt();ok(eq(mul(mul(g,h),j),mul(g,mul(h,j))),"assoc");assoc++;ok(eq(tau(mul(g,h)),mul(tau(g),tau(h)))&&eq(tau(tau(g)),g),"tame");tame+=2;
   if(psi===-1){let r=mul(g,h),r0=base.mul(g,h);ok(r.every((x,i)=>i===3||x===r0[i])&&mod(r[3]-r0[3],3)===mod(S*Math.floor((g[4]+h[4])/3),3),"carry");variation++}
  }
 }
}
ok(plus===1&&minus===(a===2?12:18),"directions");ok(plus*9*3*3+minus*9*3===(a===2?405:567),"count");census++;
}
console.log(JSON.stringify({status:"PASS",panels,rel,assoc,tame,variation,census}));
