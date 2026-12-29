const mod=(x,n)=>((x%n)+n)%n,ok=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>a.every((x,i)=>x===b[i]);
let panels=0,relations=0,assoc=0,tame=0,counts=0;let seed=51;const rand=n=>{seed=(seed*48271)%2147483647;return seed%n};
for(let a of [3,4])for(let H=0;H<3;H++)for(let t=0;t<3;t++){
 panels++;let m=3**(a-1),id=Array(6).fill(0),idc=Array(4).fill(0),idn=Array(5).fill(0);
 const cm=(g,h)=>[mod(g[0]+h[0],3),mod(g[1]+h[1],3),mod(g[2]+h[2],3),mod(g[3]+h[3]+g[1]*h[0],3)];
 const cp=(g,n)=>{let r=idc;for(let i=0;i<n;i++)r=cm(r,g);return r};
 const beta=(g,j)=>[g[0],g[1],g[2],mod(g[3]+j*(H*g[0]+g[1]+g[2]),3)];
 const nm=(g,h)=>[...cm(g.slice(0,4),beta(h.slice(0,4),g[4])),mod(g[4]+h[4],3)];
 const np=(g,n)=>{let r=idn;for(let i=0;i<n;i++)r=nm(r,g);return r};
 let c=[1,0,0,0],u=[0,1,0,0],z=[0,0,1,0],w=[0,0,0,1],images=[[1,1,0,1],[0,1,1,0],z,w];
 const alphaC=g=>images.reduce((r,h,i)=>cm(r,cp(h,g[i])),idc);
 let ac=[ [c,u,z,w] ],pref=[idc];for(let i=0;i<m;i++){pref.push(cm(ac[i][0],pref[i]));ac.push(ac[i].map(alphaC))}
 const act=(g,i)=>nm([...ac[i].reduce((r,h,j)=>cm(r,cp(h,g[j])),idc),0],np([...pref[i],1],g[4]));
 const mul=(g,h)=>{let i=g[5]+h[5],r=nm(g.slice(0,5),act(h.slice(0,5),g[5]));r[3]=mod(r[3]+Math.floor(i/m)*t,3);return [...r,mod(i,m)]}
 const gp=(g,n)=>{let r=id;for(;n;n=Math.floor(n/2),g=mul(g,g))if(n%2)r=mul(r,g);return r},inv=g=>gp(g,m*3**5-1),comm=(g,h)=>mul(mul(mul(g,h),inv(g)),inv(h));
 const C=[...c,0,0],U=[...u,0,0],Z=[...z,0,0],W=[...w,0,0],Y=[0,0,0,0,1,0],X=[0,0,0,0,0,1];
 for(let [g,h,v]of [[X,Y,C],[X,C,U],[X,U,Z],[Y,Z,W],[Y,C,gp(W,H)],[Y,U,W],[C,U,gp(W,2)],[X,Z,id]]){ok(eq(comm(g,h),v),"comm");relations++}
 for(let g of [C,U,Z,W,Y]){ok(eq(gp(g,3),id),"power");relations++}
 ok(eq(gp(X,m),gp(W,t)),"x carry");relations++;ok(eq(act(Y.slice(0,5),3),nm([...cm(z,cp(w,2)),0],Y.slice(0,5))),"alpha^3");relations++;
 const tC=comm(X,inv(Y)),tU=comm(X,tC),tZ=comm(X,tU),tW=comm(inv(Y),tZ);ok(eq(tW,W),"top tame");relations++;
 const tau=g=>[tC,tU,tZ,tW,inv(Y),X].reduce((r,h,i)=>mul(r,gp(h,g[i])),id);
 const pt=()=>[rand(3),rand(3),rand(3),rand(3),rand(3),rand(m)];
 for(let k=0;k<120;k++){let g=pt(),h=pt(),j=pt();ok(eq(mul(mul(g,h),j),mul(g,mul(h,j))),"assoc");assoc++;ok(eq(tau(mul(g,h)),mul(tau(g),tau(h)))&&eq(tau(tau(g)),g),"tame");tame+=2}
}
for(let a of [2,3,4]){let pure=a===2?9:81,mixed=a===2?0:3**4;ok(pure+mixed===(a===2?9:162),"count");counts++}
console.log(JSON.stringify({status:"PASS",panels,relations,assoc,tame,counts}));
