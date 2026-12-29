const check=(x,m)=>{if(!x)throw Error(m)};let assoc=0,tame=0,relations=0,obstacles=0;
for(let p of [3,7,11]){let mod=(a,m)=>(a%m+m)%m,inv=a=>{for(let j=1;j<p;j++)if(mod(a*j,p)===1)return j;throw Error("inv")},powmod=(a,n,m)=>{let q=1;while(n--)q=mod(q*a,m);return q};
for(let B=1;B<p;B++)for(let b=0;b<p;b++){let ks=[];for(let k=0;k<p;k++)if(mod(b-B-k*b,p)===0)ks.push(k);check(b?ks.length===1&&ks[0]===mod((b-B)*inv(b),p):ks.length===0,"obstruction");obstacles++}
for(let m of p===3?[p,p*p]:[p])for(let k=0;k<p;k++){let f=(a,b)=>mod(-a[1]*b[0]+k*Math.floor((a[1]+b[1])/p),p),add=(a,b)=>[mod(a[0]+b[0],m),mod(a[1]+b[1],p)],mul=(a,b)=>[...add(a,b),mod(a[2]+b[2]+f(a,b),p)],Q=Array.from({length:m*p},(_,n)=>[Math.floor(n/p),n%p]),eq=(a,b)=>a.every((x,i)=>x===b[i]);
let pairs=p===3?Q:Q.filter((a,i)=>i%13===0||a[0]===0);for(let a of pairs)for(let b of pairs)for(let c of pairs){check(mod(f(a,b)+f(add(a,b),c)-f(b,c)-f(a,add(b,c)),p)===0,"assoc");assoc++}
let x=[1,0,0],y=[0,1,0],c=[0,0,1],pow=(a,n)=>{let q=[0,0,0];while(n--)q=mul(q,a);return q};check(eq(pow(x,m),[0,0,0])&&eq(pow(y,p),pow(c,k))&&eq(mul(x,y),mul(mul(y,x),c)),"relations");relations++;
for(let u=1;u<p;u++){let t=powmod(u,p,p*p);check(powmod(t,p,p*p)===t,"Teich");
let T=a=>[a[0],mod(t*a[1],p),mod(t*a[2]+k*Math.floor(t*a[1]/p),p)];for(let a of pairs)for(let b of pairs){let aa=[...a,1],bb=[...b,2];check(eq(T(mul(aa,bb)),mul(T(aa),T(bb))),"tame");tame++}}
}}
text({assoc,tame,relations,obstacles});
