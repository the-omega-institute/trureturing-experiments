// Exact square-kernel pivot controls and arbitrary deficient strict ordinary pair Cauchy.
let n=0,good=0;
for(let a=1n;a<=5n;a++)for(let b=1n;b<=5n;b++)for(let c=1n;c<=5n;c++)for(let d=1n;d<=5n;d++)for(let h=1n;h<=4n;h++){
 // four nonnegative balanced rays (two positive coordinates 0,2; negatives 1,3)
 let cols=[[a,a,0n,0n],[0n,b,b,0n],[0n,0n,c,c],[d,0n,0n,d],[h,h,h,h]];
 let F=(i,j)=>cols.reduce((v,r)=>v+r[i]*r[j],0n);
 if(F(0,2)*F(1,3)>=F(0,3)*F(1,2)){
   if(F(0,0)*F(1,3)<F(0,1)*F(0,3)&&F(1,1)*F(0,2)<F(0,1)*F(1,2))throw Error("pivot product");
   good++;
 }
 n++;
}
 // Supplement nontrivial positive-product synthetic rays concentrated on same-sign covariance.
for(let a=1n;a<=8n;a++)for(let b=1n;b<=8n;b++)for(let c=1n;c<=8n;c++){
 const cols=[[2n*a,a,a,2n*a],[9n*b,8n*b,0n,b],[4n*c,c,c,4n*c]];
 const F=(i,j)=>cols.reduce((v,r)=>v+r[i]*r[j],0n);
 if(F(0,2)*F(1,3)>F(0,3)*F(1,2)){
  if(F(0,0)*F(1,3)<F(0,1)*F(0,3)&&F(1,1)*F(0,2)<F(0,1)*F(1,2))throw Error("strict pivot");
  good++;
 }n++;
}
for(let d=1n;d<10n;d++)for(let e=1n;e<=10n;e++)for(let W=2n;W<=8n;W++)for(let J=1n;J<W;J++){
 // H_DJ² = d/10 * W/J > (d/10)*(e/10), floor-A contradiction.
 if(d*W*10n<=d*e*J)throw Error("arbitrary deficiency Cauchy");n++;
}
if(!good)throw Error("no strict product panel");console.log("PASS",n,good);
