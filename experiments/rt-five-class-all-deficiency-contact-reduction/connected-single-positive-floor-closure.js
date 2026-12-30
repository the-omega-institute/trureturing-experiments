// Exact interpolation and endpoint identity controls (rational numerator arithmetic).
let n=0;for(let qi=1n;qi<=6n;qi++)for(let qj=qi+1n;qj<=12n;qj++)for(let qe=qi;qe<=qj;qe++)for(let d=1n;d<=6n;d++){
 // d_i=d/6; first endpoint kernel identity demands d_i*qj >=qi.
 if(d*qj<6n*qi)continue;
 let u=qe-qi,v=qj-qi;
 // Δ numerator over 6v, with D_i=(6-d)qi/6 and D_j(-xj/xi)=(d*qj-6qi)/6.
 let del=(v-u)*(6n-d)*qi-u*(d*qj-6n*qi);
 let floor=6n*v*qi-del;
 if(floor!==v*d*qe)throw Error("first endpoint");
 if(del>v*(6n-d)*qi)throw Error("left bound");n++;
 // Reverse: j is previous low qi; i high qj. D_j(-xj/xi)=(d*qj-6qi)/6.
 let delR=-(v-u)*(d*qj-6n*qi)+u*(6n-d)*qj;
 let floorR=6n*v*qe-delR;
 if(floorR!==v*d*qj)throw Error("last endpoint");
 if(delR>v*(6n-d)*qe)throw Error("right bound");n++;
}
for(let qe=1n;qe<=6n;qe++)for(let qi=qe;qi<=9n;qi++)for(let d=1n;d<=6n;d++){
 if(6n*qe-(6n-d)*qe!==d*qe||6n*qi-(6n-d)*qi!==d*qi)throw Error("outside");n++;
}
console.log("PASS",n)
