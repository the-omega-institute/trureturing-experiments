// Exact adjacent omitted-pair determinant controls, including rank-one PSD.
let n=0;for(let a=2n;a<=7n;a++)for(let b=1n;b<=6n;b++)for(let x=1n;x<=8n;x++)for(let y=1n;y<=8n;y++)for(let r=0n;r<=5n;r++){
 // M = outer(x,y)+outer(r,0), PSD, det = r²y².
 let m=x*x+r*r,z=x*y,w=y*y;
 const mul=(A,B)=>A.map(row=>[0,1].map(j=>row[0]*B[0][j]+row[1]*B[1][j]));
 const det=A=>A[0][0]*A[1][1]-A[0][1]*A[1][0];
 let E=[[a,b],[1n,0n]],Ft=[[0n,a-1n],[1n,b+1n]],M=[[m,z],[z,w]];
 let k=det(mul(mul(E,M),Ft));if(k!==b*(a-1n)*r*r*y*y||((k===0n)!==(r===0n)))throw Error("det");n++;
}
console.log("PASS",n);
