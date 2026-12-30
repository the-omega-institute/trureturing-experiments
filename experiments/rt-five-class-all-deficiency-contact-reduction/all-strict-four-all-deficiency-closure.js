// Exact global-gauge interval combinatorics, endpoint ratios and nested split cross determinant.
let tests=0;
for(let x=1;x<32;x++){let runs=[];for(let l=0;l<5;l++)if((x>>l&1)&&(!l||!(x>>(l-1)&1))){let r=l;while(r<4&&(x>>(r+1)&1))r++;runs.push([Math.max(0,l-1),Math.min(4,r+1)]);}
for(let l=0;l<runs.length;l++)for(let r=l+1;r<runs.length;r++){let a=runs[l],b=runs[r];if(a[1]-a[0]+1>=3&&b[1]-b[0]+1>=3){if(a.join()!=="0,2"||b.join()!=="2,4")throw Error("interval");tests++;}}}
for(let d1=1n;d1<=8n;d1++)for(let d2=1n;d2<8n;d2++)for(let Q=1n;Q<=80n;Q++){
 if(d1*d2*Q<64n)continue;
 // d1/8,d2/8,Q1=1,Q2=Q;
 let a=(8n-d2)*Q,b=d1*Q-8n;
 if(!(b>0n&&a*d1<=8n*b&&a<b*Q))throw Error("adjacent");tests++;
}
for(let a=1n;a<=8n;a++)for(let b=2n;b<=9n;b++)for(let Q1=1n;Q1<=7n;Q1++)for(let Q2=Q1+1n;Q2<=9n;Q2++)for(let h1=1n;h1<=Q1;h1++)for(let h2=1n;h2<=Q2;h2++){
 if(a*(b-1n)-b*(a+1n)!==-a-b)throw Error("coefficient det");
 if(!(Q1*Q2-(Q1-h1)*(Q2-h2)>0n))throw Error("positive Schur cross");tests++;
}
console.log("PASS",tests);
