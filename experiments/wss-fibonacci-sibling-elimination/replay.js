// Exact signed CRT lift, harmonic normalization and original Fibonacci value.
// Fixed arithmetic controls only, no exceptional-prime scan.
const ok=(b,m)=>{if(!b)throw Error(m)},mod=(x,m)=>(x%m+m)%m;
const W=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]];
function pow(a,n,m){let y=1;while(n){if(n%2)y=y*a%m;n=Math.floor(n/2);a=a*a%m}return y}
function inv(a,m){let [r,s,x,y]=[m,a,0,1];while(s){let q=Math.floor(r/s);[r,s,x,y]=[s,r-q*s,y,x-q*y]}ok(r===1,"unit");return mod(x,m)}
function fib(n){let a=0n,b=1n;for(let i=0;i<n;i++)[a,b]=[b,a+b];return a}
function choose(n,k){let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x}
function J(p,K){let chi=(p%5===1||p%5===4)?1:-1,F=fib(p-chi),B=BigInt(p),P=B**BigInt(K),sum=0n;
 for(let j=0;j<K;j++){let num=BigInt(chi*(-1)**j)*F*choose(2*j,j)*5n**BigInt(j)*F**BigInt(2*j),den=B*16n**BigInt(j)*BigInt(2*j+1);
  while(den%B===0n){ok(num%B===0n,"p-integral");den/=B;num/=B}
  sum=(sum+(num%P)*BigInt(inv(Number(den%P),Number(P))))%P
 }return Number((sum+P)%P)}
let panels=0,lifts=0,local=0,closed=0,harmonic=0,coarse=0,normalizations=0;
for(let [p,s] of [[3,2],[3,3],[7,2],[11,2]]){
 let N=p**(s+1),M=p*N,P=p*M,u=p+1,q=p-1,m=M%5,r=p%5,prim=2;
 while(new Set(Array.from({length:q},(_,t)=>pow(prim,t,p))).size!==q)prim++;
 let tau=pow(prim,P/p,P),ui=inv(u,P),a0=1,F=0,SQ=0,S_direct=0,H=0;
 ok(pow(u,N,P)===1+M,"normalized denominator");
 let H_ind=0;for(let b=1;b<P;b++)if(b%p){H_ind=mod(H_ind+W[P%5][b%5]*inv(b,P),P);harmonic++}
 for(let a=0;a<N;a++){
  let x=a0,tauInv=1;
  for(let t=0;t<q;t++){
   let b=x%M,k0=(x-b)/M,w=W[m][b%5],S=0,sum=0,ws=0,T5=0,R0=0,lSum=0;
   for(let k=0;k<p;k++){let wk=W[P%5][(b+M*k)%5];sum+=wk;S+=k*wk;H=mod(H+wk*inv(b+M*k,P),P);let j=mod((k0-k)*inv(b%p,p),p);let fine=mod(x*pow(ui,j*N,P),P);ok(fine===b+M*k,"literal affine CRT lift");ws+=j*wk;lifts++}
   for(let k=0;k<5;k++){let wk=W[P%5][(b+m*k)%5];T5+=k*wk;if(k<r){R0+=k*wk;lSum+=wk}}
   ok(sum===w&&lSum===w,"actual refinement");ok(mod(S,p)===mod(-r*inv(5,p)*T5-r*w+R0,p),"closed five-position form");closed++;
   ok(mod(ws,p)===mod(inv(b%p,p)*(k0*w-S),p),"weighted lift identity");local++;
   F=mod(F+w*inv(x,P),P);SQ=mod(SQ+inv(b%p,p)**2*(k0*w-S),p);S_direct=mod(S_direct+tauInv*ws,p);
   x=x*tau%P;tauInv=tauInv*inv(tau%p,p)%p;coarse++;
  }
  a0=a0*ui%P
 }
 let L=J(p,s+3);
 ok(H===H_ind&&H===L,"literal harmonic / original Fibonacci");ok(mod(L-F,P)%M===0,"M-divisibility");
 ok(mod(L-F,P)/M===SQ&&SQ===S_direct,"exact sibling quotient");normalizations++;panels++;
}
console.log("PASS",{panels,lifts,local,closed,harmonic,coarse,normalizations});
