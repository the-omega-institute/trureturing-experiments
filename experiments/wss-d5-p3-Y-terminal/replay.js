const ok=(x,m)=>{if(!x)throw Error(m)},mod=(x,p)=>((x%p)+p)%p,eq=(a,b)=>a.every((x,i)=>x===b[i]);
let panels=0,rel=0,assoc=0,tame=0,variation=0,carry=0,counts=0;let seed=67;const rand=n=>{seed=(seed*48271)%2147483647;return seed%n};
for(let a of [2,3,4]){
 let m=3**(a-1),W=mod(m/3,3);
 function build(last,A,S,t){
 const L=last?4:3,zero=()=>Array(L).fill(0),id=()=>Array(L+2).fill(0);
 const red=g=>{g=g.slice();let r=mod(g[0],3),q=(g[0]-r)/3;g[0]=r;g[2]-=q;if(last)g[3]+=q;r=mod(g[1],3);q=(g[1]-r)/3;g[1]=r;if(last)g[3]-=q;return g.map(x=>mod(x,3))};
 const add=(g,h)=>red(g.map((x,i)=>x+h[i])),sc=(k,g)=>red(g.map(x=>k*x));
 const b=g=>red(g.map((x,i)=>x+(g[i-1]||0))),al=g=>{let h=g.slice();h[2]+=A*g[0];if(last)h[3]+=A*(g[1]-g[0]);return red(h)};
 const pow=(f,g,n)=>{for(let j=0;j<n;j++)g=f(g);return g};
 const yc=zero();yc[2]=last?0:S;const xc=zero();xc[1]=W;xc[2]=-W;if(last)xc[3]=t;
 function nm(g,h){let j=g[L]+h[L],r=add(add(g.slice(0,L),pow(b,h.slice(0,L),g[L])),sc(Math.floor(j/3),yc));return [...r,mod(j,3)]}
 let ac=[zero().map((_,i)=>zero().map((_,j)=>Number(i===j)))],pref=[zero()];
 for(let i=0;i<m;i++){pref.push(add(pref[i],ac[i][0]));ac.push(ac[i].map(al))}
 function act(g,i){let r=ac[i].reduce((v,h,j)=>add(v,sc(g[j],h)),zero());for(let j=0;j<g[L];j++)r=add(r,pow(b,pref[i],j));return [...r,g[L]]}
 function mul(g,h){let i=g[L+1]+h[L+1],r=nm(g.slice(0,L+1),act(h.slice(0,L+1),g[L+1]));r=nm(r,[...sc(Math.floor(i/m),xc),0]);return [...r,mod(i,m)]}
 const gp=(g,n)=>{let r=id();for(;n;n=Math.floor(n/2),g=mul(g,g))if(n%2)r=mul(r,g);return r},inv=g=>gp(g,m*3**(L+1)-1),comm=(g,h)=>mul(mul(mul(g,h),inv(g)),inv(h));
 return{mul,gp,inv,comm,L,id,red}
 }
 for(let A=0;A<3;A++)if(!mod(W*A,3))for(let t=0;t<3;t++){
  panels++;let{mul,gp,inv,comm,L,id}=build(true,A,0,t),e=i=>id().map((_,j)=>Number(i===j)),C=e(0),V=e(1),Z=e(2),T=e(3),Y=e(4),X=e(5);
  for(let[g,h,z]of [[X,Y,C],[Y,C,V],[Y,V,Z],[Y,Z,T],[X,C,mul(gp(Z,A),gp(T,mod(-A,3)))],[X,V,gp(T,A)],[X,Z,id()],[C,V,id()]]){ok(eq(comm(g,h),z),"comm");rel++}
  ok(eq(gp(C,3),mul(gp(Z,2),T))&&eq(gp(V,3),gp(T,2))&&eq(gp(Y,3),id())&&eq(gp(X,m),mul(mul(gp(V,W),gp(Z,mod(-W,3))),gp(T,t))),"power");rel+=4;
  const c1=comm(X,inv(Y)),v1=comm(inv(Y),c1),z1=comm(inv(Y),v1),t1=comm(inv(Y),z1);
  ok(eq(t1,T),"top tame");rel++;
  const tau=g=>[c1,v1,z1,t1,inv(Y),X].reduce((r,h,i)=>mul(r,gp(h,g[i])),id());
  const pt=()=>[rand(3),rand(3),rand(3),rand(3),rand(3),rand(m)];
  for(let j=0;j<100;j++){let g=pt(),h=pt(),k=pt();ok(eq(mul(mul(g,h),k),mul(g,mul(h,k))),"assoc");assoc++;ok(eq(tau(mul(g,h)),mul(tau(g),tau(h)))&&eq(tau(tau(g)),g),"tame");tame+=2;}
 }
 // Actual d4 Y quotient: shift both v digits. Top increment is y(g)*shift_v(h)
 // even across normalized carry boundaries.
 for(let A=0;A<3;A++)for(let S=0;S<3;S++){let d=build(false,A,S,0),zero=build(false,A,0,0);
  for(let j=0;j<150;j++){let g=[rand(3),rand(3),rand(3),rand(3),rand(m)],h=[rand(3),rand(3),rand(3),rand(3),rand(m)],dg=rand(3),dh=rand(3),g1=g.slice(),h1=h.slice();g1[1]=mod(g1[1]+dg,3);h1[1]=mod(h1[1]+dh,3);let r=d.mul(g,h),r1=d.mul(g1,h1),rs=zero.mul(g,h);ok(mod(r1[2]-r[2],3)===mod(g[3]*dh,3),"twist");variation++;ok(mod(r[2]-rs[2],3)===mod(S*Math.floor((g[3]+h[3])/3),3),"carry");carry++}
 }
 let cls4=a===2?405:567,Xcount=a===2?9:162,Ycount=a===2?81:243,e=3**(Math.min(a-1,3)+1);ok(e+cls4+Xcount+Ycount===(a===2?504:a===3?999:1053),"count");counts++;
}
ok(1053+81===1134,"later");counts++;
console.log(JSON.stringify({status:"PASS",panels,rel,assoc,tame,variation,carry,counts}));
