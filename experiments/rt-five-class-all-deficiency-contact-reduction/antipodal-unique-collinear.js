// Exact antipodal projection and strict-four terminal full-diagonal identities.
let n=0;
for(let den=3n;den<=15n;den++)for(let t=1n;t<den;t++)for(let P=1n;P<=4n;P++)for(let Q=1n;Q<=4n;Q++)for(let a=-5n;a<=5n;a++){
 // P,Q rational /den, axial a integer/den; gains numerator over den².
 let D=den*den,c1=D+P*a,c2=D-Q*a,c12=D-P*Q;
 if(c1<t*den||c2<t*den||c12<t*den)continue;
 if(c1*c2<t*den*D||c1*c2<=t*den*c12)throw Error("antipodal interposed");n++;
}
for(let q4=1n;q4<=7n;q4++)for(let q3=q4+1n;q3<=10n;q3++)for(let q5=q3+1n;q5<=12n;q5++){
 // x4=q5, x3=-q5, x5=q3-q4, row 5 requires d5=1.
 let x4=q5,x3=-q5,x5=q3-q4;
 if(q4*x4+q3*x3+q5*x5!==0n)throw Error("last");n++;
 // Mirror: q5<q3<q4 relabel low/high; x4=q3, x3=-q5(high), x5=q5(high)-q3.
 let w4=q3,w3=-q5,w5=q5-q3;
 if(q3*w3+q5*w4!==0n||w3+w4+w5!==0n)throw Error("mirror");n++;
}
for(let m=1;m<16;m++)for(let l=0;l<4;l++)if((m>>l&1)&&(!l||!(m>>(l-1)&1))){
 let r=l;while(r<3&&(m>>(r+1)&1))r++;
 let L=Math.max(0,l-1),R=Math.min(3,r+1);
 if(R-L===2){if(!(m>>((L+R)/2)&1))throw Error("middle deficient");n++}
}
console.log("PASS",n);
