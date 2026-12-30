// Exact rational slope signs and nonnegative reconstruction controls.
let q=0;
for(let h=1;h<=6;h++)for(let j=-20;j<=-1;j++)if(1+h*j<0)for(let m=h+1;m<=h+6;m++)for(let l=-8;l<=8;l++){
 if(1+j*m>=0)throw Error("forbidden low-high");
 if(1+j*l<0&&l<h){if(!(l>0&&1+h*l>0&&1+l*m>0))throw Error("remaining low signs");q++}
}
for(let h=2;h<=7;h++)for(let b=1;b<h;b++)for(let j=-6;j<0;j++)for(let m=-6;m<0;m++)for(let l=h+1;l<=h+4;l++){
 let low=[b,j,m],z=[2,3,5],den=l-h,eta=z.reduce((v,x,i)=>v+x*(h-low[i]),0);
 let k=den*z.reduce((v,x)=>v+x,0)+eta;
 if(!(eta>0&&k>0&&h*k===den*z.reduce((v,x,i)=>v+x*low[i],0)+l*eta))throw Error("mean");
 q++;
}
console.log("PASS",q);
