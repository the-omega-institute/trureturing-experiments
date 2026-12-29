const mod=(x,p)=>((x%p)+p)%p,ok=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>a.every((x,i)=>x===b[i]);
let panels=0,rel=0,assoc=0,tame=0,carry=0,digits=0,census=0;let seed=67;const rand=n=>{seed=(seed*48271)%2147483647;return seed%n};
for(let a of [2,3,4]){let m=3**(a-1),W=mod(m/3,3),T=a===2?1:a===3?2:0,F=mod(W+T,3);
 function build(A,H,S){
  const zero=()=>Array(5).fill(0),id=()=>Array(7).fill(0),red=g=>{g=g.slice();let r=mod(g[0],3),q=(g[0]-r)/3;g[0]=r;g[2]-=q;g[3]+=q;g[4]-=q;r=mod(g[1],3);q=(g[1]-r)/3;g[1]=r;g[3]-=q;g[4]+=q;r=mod(g[2],3);q=(g[2]-r)/3;g[2]=r;g[4]-=q;return g.map(v=>mod(v,3))};
  const add=(g,h)=>red(g.map((v,i)=>v+h[i])),sc=(k,g)=>red(g.map(v=>k*v)),be=g=>red(g.map((v,i)=>v+(g[i-1]||0))),al=g=>red([g[0],g[1],g[2]+A*g[0],g[3]-A*g[0]+A*g[1],g[4]+H*g[0]-A*g[1]+A*g[2]]);
  const pow=(f,g,n)=>{for(let i=0;i<n;i++)g=f(g);return g},yc=[0,0,0,0,S],xc=[0,W,-W,T,F];
  function nm(g,h){let j=g[5]+h[5],r=add(add(g.slice(0,5),pow(be,h.slice(0,5),g[5])),sc(Math.floor(j/3),yc));return [...r,mod(j,3)]}
  let ac=[[...Array(5)].map((_,i)=>zero().map((_,j)=>Number(i===j)))],pref=[zero()];
  for(let i=0;i<m;i++){pref.push(add(pref[i],ac[i][0]));ac.push(ac[i].map(al))}
  function act(g,i){let r=ac[i].reduce((v,h,j)=>add(v,sc(g[j],h)),zero());for(let j=0;j<g[5];j++)r=add(r,pow(be,pref[i],j));return [...r,g[5]]}
  function mul(g,h){let i=g[6]+h[6],r=nm(g.slice(0,6),act(h.slice(0,6),g[6]));r=nm(r,[...sc(Math.floor(i/m),xc),0]);return [...r,mod(i,m)]}
  const gp=(g,n)=>{let r=id();for(;n;n=Math.floor(n/2),g=mul(g,g))if(n%2)r=mul(r,g);return r},inv=g=>gp(g,m*3**6-1),comm=(g,h)=>mul(mul(mul(g,h),inv(g)),inv(h));return{mul,gp,inv,comm,id,red};
 }
 for(let A=0;A<3;A++)if(!mod(W*A,3))for(let H=0;H<3;H++)for(let S=0;S<3;S++){
  panels++;let f=build(A,H,S),base=build(A,H,0),{mul,gp,inv,comm,id,red}=f,e=i=>id().map((_,j)=>Number(i===j)),C=e(0),V=e(1),Z=e(2),U=e(3),t=e(4),Y=e(5),X=e(6);
  const c=(l,h,j,k,s)=>[...red([l,h,j,k,s]),0,0];
  for(let[g,h,z]of [[X,Y,C],[Y,C,V],[Y,V,Z],[Y,Z,U],[Y,U,t],[X,C,c(0,0,A,-A,H)],[X,V,c(0,0,0,A,-A)],[X,Z,gp(t,A)],[X,U,id()],[C,V,id()]]){ok(eq(comm(g,h),z),"comm");rel++}
  ok(eq(gp(C,3),c(0,0,-1,1,-1))&&eq(gp(V,3),c(0,0,0,-1,1))&&eq(gp(Z,3),c(0,0,0,0,-1))&&eq(gp(Y,3),gp(t,S))&&eq(gp(X,m),c(0,W,-W,T,F)),"powers");rel+=5;
  let c1=comm(X,inv(Y)),v1=comm(inv(Y),c1),z1=comm(inv(Y),v1),u1=comm(inv(Y),z1),t1=comm(inv(Y),u1);ok(eq(t1,inv(t)),"top");rel++;
  const tau=g=>[c1,v1,z1,u1,t1,inv(Y),X].reduce((r,h,i)=>mul(r,gp(h,g[i])),id());
  const pt=()=>[rand(3),rand(3),rand(3),rand(3),rand(3),rand(3),rand(m)];
  for(let i=0;i<70;i++){let g=pt(),h=pt(),j=pt(),r=mul(g,h),r0=base.mul(g,h);ok(eq(mul(r,j),mul(g,mul(h,j))),"assoc");assoc++;ok(eq(tau(r),mul(tau(g),tau(h)))&&eq(tau(tau(g)),g),"tame");tame+=2;ok(r.every((x,i)=>i===4||x===r0[i])&&mod(r[4]-r0[4],3)===mod(S*Math.floor((g[5]+h[5])/3),3),"carry");carry++}
 }
 let co=[0,m],v=m;for(let j=2;j<=5;j++){v=v*(m-j+1)/j;co.push(v)}let count=0;
 for(let A=0;A<3;A++)for(let B=0;B<3;B++)for(let C=0;C<3;C++){let f=co.slice();for(let j=0;j<6;j++){let r=mod(f[j],3),q=(f[j]-r)/3;f[j]=r;if(j+2<6)f[j+2]+=q*A;if(j+3<6)f[j+3]+=q*B;if(j+4<6)f[j+4]+=q*C}let yes=f.every(v=>!v);ok(yes===(a===2?A===2&&B===1&&C===0:a===3?A===0||A===2:true),"digits");if(yes)count++;digits++}
 let pure=count*9,yy=(a===2?27:81)*3*3;ok(pure+yy===(a===2?252:a===3?891:972),"census");census++;
}
console.log(JSON.stringify({status:"PASS",panels,rel,assoc,tame,carry,digits,census}));
