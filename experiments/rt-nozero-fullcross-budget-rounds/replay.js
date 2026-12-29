const assert=x=>{if(!x)throw Error("assert")};function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);let d=gcd(a,b);return [a/d,b/d]}const A=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),cmp=(x,y)=>x[0]*y[1]-y[0]*x[1],one=Q(1),min=(x,y)=>cmp(x,y)<=0n?x:y,le=(x,y)=>assert(cmp(x,y)<=0n),mass=(n,p,s)=>min(p,M(n,s));
let rounds=0,tails=0,rates=0,caps=0,thresholds=0;
for(let m=2;m<=18;m++)for(let first=0;first<=1;first++)for(let last=0;last<=1;last++)for(let b of [2n,3n,5n])for(let k of [1n,2n,7n]){
 let a=Array.from({length:2*m-1},(_,i)=>i%2);if(first)a.unshift(1);if(last)a.push(1);
 let S=a.flatMap((v,i)=>v===0?[i]:[]),T=a.flatMap((v,i)=>v===1?[i]:[]);assert(S.length===m);
 let n=a.map((_,i)=>Q(b**BigInt(a.length-1-i))),p=a.map((_,i)=>Q(b**BigInt(i))),kap=Q(1n,b),lam=Q(b-1n,b);
 for(let j=1;j<m;j++){let x=T.filter(i=>S[j-1]<i&&i<S[j]);assert(x.length===1);
 le(n[S[j]],M(kap,n[x[0]]));le(p[S[j-1]],M(kap,p[x[0]]));
 for(let h of [0,1,2,3,4]){let s=D(M(Q(b**BigInt(h)),p[S[j-1]]),n[S[j]]);le(min(mass(n[S[j]],p[S[j]],s),mass(n[S[j-1]],p[S[j-1]],s)),M(kap,mass(n[x[0]],p[x[0]],s)));thresholds++}
 if(j>=2){le(n[S[j]],M(M(kap,kap),n[S[j-1]]));tails++}
 }
 let x=T.find(i=>S[0]<i&&i<S[1]);le(Q(b**BigInt(2*m-3)),n[x]);
 const delta=D(Q(1),M(Q(4n*k),n[x])),t=A(one,Q(-delta[0],delta[1])),B=M(M(delta,lam),A(Q(2),D(M(delta,lam),t)));
 le(M(Q(2),M(delta,lam)),B);le(M(Q(k),M(n[x],B)),one);caps++;
 le(M(Q(2n*k),M(lam,delta)),Q(1n,b**BigInt(2*m-3)));rates++;rounds++;
}
console.log(JSON.stringify({rounds,tails,rates,caps,thresholds}));
