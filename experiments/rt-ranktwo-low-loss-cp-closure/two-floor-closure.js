let n=0;const ck=b=>{if(!b)throw Error("bad "+n);n++};const dot=(a,b)=>a[0]*b[0]+a[1]*b[1];for(let a=1n;a<=20n;a++)for(let b=1n;b<=15n;b++){
 // slopes b/h/l = a/(3b), 2a/(3b), (2a+b)/(3b) respectively, j chosen below -1/s_b
 let B=[-3n*b,-a],K=[3n*b,2n*a],L=[-3n*b,-(2n*a+b)],J=[-a,4n*b];
 ck(dot(B,K)<0n);ck(dot(B,L)>0n);ck(dot(K,L)<0n);ck(dot(B,J)<0n);ck(dot(K,J)>0n);ck(dot(J,L)<0n);
 let J0=[-a,3n*b];ck(dot(B,J0)===0n);ck(dot(J0,L)<0n);
 // b and k span plane, equality of both projections implies identity
 ck(B[0]*K[1]-B[1]*K[0]!==0n);
 // direct span with o coordinate unique and two other factors
 const U=[a,1n,1n],V=[0n,b,0n],W=[0n,0n,b];ck(U[0]*V[1]*W[2]!==0n);
}console.log("PASS",n);
