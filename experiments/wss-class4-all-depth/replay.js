const ok=(x,m)=>{if(!x)throw Error(m)},mod=(x,p)=>((x%p)+p)%p,eq=(a,b)=>a.every((v,i)=>v===b[i]),b2=n=>n*(n-1)/2,b3=n=>n*(n-1)*(n-2)/6;
let panels=0,rel=0,assoc=0,tame=0,carry=0,census=0;let seed=69;const rand=n=>{seed=(seed*48271)%2147483647;return seed%n};
for(let a of [2,3,4]){let m=3**(a-1),mu=mod(m/3,3),W=mu,nneg=0,nmix=0,ntriple=0;
 for(let V=0;V<3;V++)if(!mod(mu*(V+1),3)){nneg++;
  function build(S,R){
   const red=g=>{let[c,u,v,z,w]=g,r=mod(c,3),k=(c-r)/3;return [r,mod(u,3),mod(v,3),mod(z+V*k,3),mod(w-k,3)]};
   const add=(g,h)=>red(g.map((x,i)=>x+h[i])),sc=(k,g)=>red(g.map(x=>k*x));
   const al=(g,i)=>{let[c,u,v,z,w]=g;return red([c,u+i*c,v,z+i*u+b2(i)*c,w])},
         be=(g,j)=>{let[c,u,v,z,w]=g;return red([c,u,v+j*c,z,w+j*v+b2(j)*c])};
   const yc=[0,V,0,S,R],xc=[0,0,W,0,mod(-W,3)];
   function nm(g,h){let j=g[5]+h[5],r=add(add(g.slice(0,5),be(h.slice(0,5),g[5])),sc(Math.floor(j/3),yc));return [...r,mod(j,3)]}
   function act(g,i){let v=al(g.slice(0,5),i),q=red([i,b2(i),0,b3(i),0]);for(let j=0;j<g[5];j++)v=add(v,be(q,j));return [...v,g[5]]}
   function mul(g,h){let i=g[6]+h[6],r=nm(g.slice(0,6),act(h.slice(0,6),g[6]));r=nm(r,[...sc(Math.floor(i/m),xc),0]);return [...r,mod(i,m)]}
   const id=Array(7).fill(0),gp=(g,n)=>{let r=id;for(;n;n=Math.floor(n/2),g=mul(g,g))if(n%2)r=mul(r,g);return r},inv=g=>gp(g,m*3**6-1),comm=(g,h)=>mul(mul(mul(g,h),inv(g)),inv(h));
   return{mul,gp,inv,comm,id};
  }
  for(let S=0;S<3;S++)for(let R=0;R<3;R++){panels++;let{mul,gp,inv,comm,id}=build(S,R),base=build(0,0),e=i=>id.map((_,j)=>Number(i===j)),C=e(0),U=e(1),J=e(2),Z=e(3),T=e(4),Y=e(5),X=e(6);
   for(let[g,h,z]of [[X,Y,C],[X,C,U],[Y,C,J],[X,U,Z],[Y,J,T],[X,J,id],[Y,U,id],[C,U,id],[C,J,id]]){ok(eq(comm(g,h),z),"comm");rel++}
   ok(eq(gp(C,3),mul(gp(Z,V),gp(T,2)))&&eq(gp(Y,3),mul(mul(gp(U,V),gp(Z,S)),gp(T,R)))&&eq(gp(X,m),mul(gp(J,W),gp(T,mod(-W,3)))),"power");rel+=3;
   const c1=comm(X,inv(Y)),u1=comm(X,c1),v1=comm(inv(Y),c1),z1=comm(X,u1),t1=comm(inv(Y),v1);ok(eq(z1,inv(Z))&&eq(t1,inv(T)),"top");rel+=2;
   const tau=g=>[c1,u1,v1,z1,t1,inv(Y),X].reduce((r,h,i)=>mul(r,gp(h,g[i])),id);
   const pt=()=>[rand(3),rand(3),rand(3),rand(3),rand(3),rand(3),rand(m)];
   for(let j=0;j<70;j++){let g=pt(),h=pt(),k=pt();ok(eq(mul(mul(g,h),k),mul(g,mul(h,k))),"assoc");assoc++;ok(eq(tau(mul(g,h)),mul(tau(g),tau(h)))&&eq(tau(tau(g)),g),"tame");tame+=2;
    let r=mul(g,h),r0=base.mul(g,h),q=Math.floor((g[5]+h[5])/3);ok(r.every((x,i)=>i===3||i===4||x===r0[i])&&mod(r[3]-r0[3],3)===mod(q*S,3)&&mod(r[4]-r0[4],3)===mod(q*R,3),"vector carry");carry++;
   }
  }
 }
 for(const[A,D]of [[1,0],[1,1],[1,2],[0,1]])if(!mod(mu*(A-D),3))nmix++;
 ntriple=mu===0?1:0;ok((nneg*9*9+nmix*9*9*3)===(a===2?324:1215),"d6 p3");ok(ntriple*9*9*9===(a===2?0:729),"d7 p3");census+=2;
}
for(let p of [7,11,13,17])for(let a of [2,3,4]){let pair=0,tr=0;for(let V=0;V<p;V++){let chars=[a>=3||V===0,V===0,true];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)if(chars[i]&&chars[j])pair+=p**4;if(chars.every(Boolean))tr+=p**5}
ok(pair===(a===2?3*p**4:2*p**4+p**5),"d6");ok(tr===p**5,"d7");census+=2}
console.log(JSON.stringify({status:"PASS",panels,rel,assoc,tame,carry,census}));
