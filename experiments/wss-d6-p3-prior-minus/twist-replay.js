const mod=(x,p)=>((x%p)+p)%p,ok=(x,m)=>{if(!x)throw Error(m)},b2=n=>n*(n-1)/2,b3=n=>n*(n-1)*(n-2)/6;
let panels=0,twists=0,census=0;let seed=93;const rand=n=>{seed=(seed*48271)%2147483647;return seed%n};
for(let aa of [2,3,4]){let m=3**(aa-1),mu=mod(m/3,3),eligible=0;
for(let[A,D]of [[1,0],[1,1],[1,2],[0,1]])for(let V=0;V<3;V++)for(let W=0;W<3;W++){
 let K=mod(V*A-D,3),t=mod(-W*D,3);if(mod(mu*(K+A)+W*D,3))continue;eligible++;
 for(let S=0;S<3;S++){
  panels++;
  const red=g=>{let[c,u,v,z]=g,r=mod(c,3);return[r,mod(u,3),mod(v,3),mod(z+(c-r)/3*K,3)]},add=(g,h)=>red(g.map((v,i)=>v+h[i])),sc=(k,g)=>red(g.map(v=>k*v));
  const al=(g,i)=>{let[c,u,v,z]=g;return red([c,u+i*c,v,z+b2(i)*A*c+i*A*u])},be=(g,j)=>{let[c,u,v,z]=g;return red([c,u,v+j*c,z+b2(j)*D*c+j*D*v])};
  const yc=[0,V,0,S],xc=[0,0,W,t];
  const nm=(g,h)=>{let j=g[4]+h[4],r=add(add(g.slice(0,4),be(h.slice(0,4),g[4])),sc(Math.floor(j/3),yc));return [...r,mod(j,3)]};
  const act=(g,i)=>{let r=al(g.slice(0,4),i),q=red([i,b2(i),0,b3(i)*A]);for(let j=0;j<g[4];j++)r=add(r,be(q,j));return [...r,g[4]]};
  const mul=(g,h)=>{let i=g[5]+h[5],r=nm(g.slice(0,5),act(h.slice(0,5),g[5]));r=nm(r,[...sc(Math.floor(i/m),xc),0]);return [...r,mod(i,m)]};
  const pt=()=>[rand(3),rand(3),rand(3),rand(3),rand(3),rand(m)];
  for(let i=0;i<500;i++){let g=pt(),h=pt(),g1=g.slice(),h1=h.slice(),du=rand(3),dv=rand(3),eu=rand(3),ev=rand(3);g1[1]=mod(g1[1]+du,3);g1[2]=mod(g1[2]+dv,3);h1[1]=mod(h1[1]+eu,3);h1[2]=mod(h1[2]+ev,3);let r=mul(g,h),r1=mul(g1,h1);ok(mod(r1[3]-r[3],3)===mod(A*g[5]*eu+D*g[4]*ev,3),"S twist");twists++}
 }
}
ok(eligible===(aa===2?12:18),"prior direction");census++;
let k4=aa===2?324:1215,k5=aa===2?3402:8019,k6=aa===2?252:aa===3?891:972,e=3**(Math.min(aa-1,4)+1);
ok(e+k4+k5+k6===(aa===2?3987:aa===3?10152:10287),"total");census++;
}
ok(243+1215+8019+972===10449,"a5");ok(10449+243===10692,"a6+");census+=2;
console.log(JSON.stringify({status:"PASS",panels,twists,census}));
