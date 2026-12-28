// Independent rational Möbius matrix audit for exact pair-only decomposition.
const ck=x=>{if(!x)throw Error('failure')},abs=a=>a<0n?-a:a,gcd=(a,b)=>{while(b!==0n){[a,b]=[b,a%b]}return abs(a)},q=(a,b=1n)=>{let g=gcd(a,b);return [a/g,b/g]},add=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),sub=(x,y)=>add(x,[-y[0],y[1]]),mul=(x,y)=>q(x[0]*y[0],x[1]*y[1]),lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
let counts={profiles:0,noncycle:0,box:0,mobius:0,endpointSigns:0,positiveDeterminant:0};
for(let N=3;N<=18;N++){
 const n=BigInt(N),R=100n*n*n,Z=100n*n*R**(n-1n),A=Z-1n,g=q(1n,5n*n),one=q(1n),twoFifths=q(2n,5n);
 const rho2=(i,j)=>q(Z*Z,A*A*R**BigInt(Math.abs(i-j))),d=Array.from({length:N},()=>q(1n));
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  if(j===i+1||(i===0&&j===N-1))continue;
  let other=mul(rho2(i,j),q(g[1],g[0]));ck(lt(other,g));d[i]=sub(d[i],g);d[j]=sub(d[j],other);counts.noncycle++;
 }
 let [a,b,c,e]=[1n,0n,0n,1n];
 for(let k=1;k<=N;k++){
  let i=k%N,prev=(i+N-1)%N,s=rho2(prev,i);
  ck(lt(q(4n,5n),d[i]));ck(lt(mul(s,q(2n*d[prev][1],d[prev][0])),mul(d[i],q(1n,2n))));counts.box++;
  // Integer matrix for x -> d_i - s_i/x, multiply on left and primitive-normalize.
  let den=d[i][1]*s[1],D=d[i][0]*s[1],S=s[0]*d[i][1];
  [a,b,c,e]=[D*a-S*c,D*b-S*e,den*a,den*b];let v=gcd(gcd(a,b),gcd(c,e));[a,b,c,e]=[a/v,b/v,c/v,e/v];counts.mobius++;
 }
 ck(a*e-b*c>0n);counts.positiveDeterminant++;
 const polynomial=(x)=>c*x[0]*x[0]+(e-a)*x[0]*x[1]-b*x[1]*x[1];
 const lo=mul(d[0],q(1n,2n)),hi=d[0];
 ck(c*lo[0]+e*lo[1]>0n&&c*hi[0]+e*hi[1]>0n);ck(polynomial(lo)<0n);ck(polynomial(hi)>0n);counts.endpointSigns+=2;
 counts.profiles++;
}
console.log(counts);
