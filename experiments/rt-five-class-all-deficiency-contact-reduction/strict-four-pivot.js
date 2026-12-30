// Exact endpoint Schur numerator comparisons for Brownian-minus-diagonal.
let n=0;
for(let d=1n;d<=8n;d++)for(let e=1n;e<=8n;e++)for(let u=1n;u<=8n;u++)for(let v=1n;v<=8n;v++){
 // d_i = [d,e,u,v]/8; make Q_j consecutive geometric large enough for PSD adjacent.
 const D=[d,e,u,v], Q=[1n,64n,4096n,262144n];
 for(let i=0;i<3;i++)if(D[i]*D[i+1]*Q[i+1]<64n*Q[i])throw Error("adjacent");
 for(let j=1;j<4;j++)for(let k=j+1;k<4;k++){if(D[0]*Q[j]<8n*Q[0])throw Error("left");n++}
 for(let j=0;j<3;j++)for(let k=j+1;k<3;k++){if(D[3]*Q[3]<8n*Q[k])throw Error("right");n++}
 for(let m=0n;m<=3n;m++){const w=[0n,m,m+1n,m+2n];if(w.slice(1).some(x=>D[0]*x<8n*w[0]))throw Error("zero left");n++;const z=w.slice().reverse();if(z.slice(0,3).some((x,i)=>D[3]*Q[3]*x<8n*Q[i]*z[3]))throw Error("zero right");n++}
}
console.log("PASS",n);
