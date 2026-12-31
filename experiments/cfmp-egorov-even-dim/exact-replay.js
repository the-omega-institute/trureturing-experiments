"use strict";
function replay(){

const mul=(a,b)=>{let r=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]+=a[i]*b[j];return r};
const pow=(a,n)=>{let r=[1n];for(let j=0;j<n;j++)r=mul(r,a);return r};
const B=(n,i)=>mul(pow([0n,1n,1n],i),pow([1n,2n],n-2*i));
let polynomialPanels=0, endpointPanels=0, anglePanels=0, cubeGramPanels=0;
function ok(x){if(!x)throw Error("check failed")}
for(let n=2;n<=80;n+=2)for(let i=0;i<=n/2;i++){
 const p=n-2*i, A=B(n,i), r=Array(n-1).fill(0n);
 const terms=[[i-2,i*(i-1)/2],[i-1,i*(1+2*p)],[i,2*p*(p-1)]];
 for(const [j,w] of terms)if(w){ok(j>=0&&j<=(n-2)/2);const b=B(n-2,j);for(let l=0;l<b.length;l++)r[l]+=BigInt(w)*b[l]}
 ok(terms.some(t=>t[1]>0));for(let k=0;k<=n-2;k++)ok(r[k]===BigInt((k+2)*(k+1)/2)*A[k+2]);polynomialPanels++;
 let e=0n;for(let k=0;k<A.length;k++)e+=(k%2?-1n:1n)*A[k]*2n**BigInt(n-k);
 ok(e===(i===n/2?((i%2?-1n:1n)):0n));endpointPanels++;
}
for(let n=4;n<=80;n+=2)for(let d=1;d<=100;d++){
 // c = (n*d-(d-1))/(n*(n-1)*d), strictly above 1/n and <=1/(n-1)
 const N=BigInt(n*d-d+1),D=BigInt(n*(n-1)*d);
 ok(N*BigInt(n)>D && N*BigInt(n-1)<=D);
 // c'=N/(D-2N)
 ok(N*BigInt(n-2)>D-2n*N && N*BigInt(n-3)<=D-2n*N);
 // Schur identity (c+2c²/(1-c))/(1-2c²/(1-c)))=c/(1-2c)
 ok((N*(D-N)+2n*N*N)*(D-2n*N)===N*(D*(D-N)-2n*N*N)); anglePanels++;
 // regular cube and simplex Klein radius and endpoint threshold
 ok(BigInt(n)*N<=D+N);
 ok(BigInt(n)*(BigInt(n)*N-D)<=D+N); cubeGramPanels++;
}
return {polynomialPanels,endpointPanels,anglePanels,cubeGramPanels};
// Replay output: {"polynomialPanels":860,"endpointPanels":860,"anglePanels":3900,"cubeGramPanels":3900}
}
console.log(JSON.stringify(replay()));
