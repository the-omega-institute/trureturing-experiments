const assert=x=>{if(!x)throw Error("assert")};let wedge=0,orders=0,elim=0,pivots=0,ratios=0;
for(let d=40;d<=160;d+=8){let h=d/2,q=d/4,e=d/16;for(let g=1;g<=e;g++)for(let s=1;s<g;s++)for(let x=q-e;x<=q+e;x++)for(let y=3*q-e;y<=3*q+e;y++){
 assert(g<x&&x<h+s&&h+s-g<h);assert(h+s<y&&y<d&&d-(h+s)<h);wedge++;
 }}
for(let a=1;a<=15;a++)for(let x=a+1;x<=16;x++)for(let y=x+1;y<=17;y++)for(let b=y+1;b<=18;b++)for(let z=0;z<=20;z++){
 // labels ordered here decreasing price by integer rank. Orthogonal ties excluded.
 if(z===x||z===y)continue;const canA=z<x,canB=z>y;assert(!(canA&&canB));
 if(!canA)assert(a<x&&x<z);if(!canB)assert(z<y&&y<b);orders++;
}
// Normalized synthetic elimination with small endpoint/third transverse coordinates.
for(let d=20;d<=60;d++)for(let va=0;va<=2;va++)for(let vb=0;vb<=2;vb++)for(let vz=0;vz<=2;vz++)for(let hy=-2;hy<=2;hy++){
 if(va&&vb)continue;let Da=d*d+hy*va,Db=d*d+hy*vb,Dz=-d*d+hy*vz;
 assert(Da>0&&Db>0&&Dz<0);elim++;
}
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}function Q(a,b=1n){a=BigInt(a);b=BigInt(b);let d=gcd(a,b);return [a/d,b/d]}const M=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>Q(x[0]*y[1],x[1]*y[0]),cmp=(x,y)=>x[0]*y[1]-y[0]*x[1],eq=(x,y)=>assert(cmp(x,y)===0n),le=(x,y)=>assert(cmp(x,y)<=0n);
for(let den=10n;den<=30n;den++)for(let k=1n;k<=5n;k++)for(let base of [10n,50n,200n]){
 let t=Q(den-1n,den),h=[0n,1n,2n,3n].map(i=>Q(den+i,den)),W=[0n,1n,2n,3n].map(i=>Q(base**(3n-i))),d=Q(1n,k);
 const C=(i,j)=>i<j?M(t,D(h[j],h[i])):M(t,D(h[i],h[j]));
 const L=(i,j)=>i===j?W[i]:M(Q(k),M(D(C(i,j),t),W[Math.max(i,j)]));
 for(let j of [0,3])for(let i=0;i<4;i++)for(let l=i+1;l<4;l++)if(i!==j&&l!==j){
  if(j===3){eq(D(L(i,j),L(l,j)),D(C(i,l),t));if(cmp(M(L(l,j),L(l,j)),M(L(l,l),L(j,j)))>0n)continue;le(D(M(L(i,j),L(l,j)),L(j,j)),M(d,L(i,l)));}
  else{eq(D(L(j,l),L(j,i)),M(D(W[l],W[i]),D(C(i,l),t)));if(cmp(M(L(j,i),L(j,i)),M(L(j,j),L(i,i)))>0n)continue;le(D(M(L(j,i),L(j,l)),L(j,j)),M(d,L(i,l)));}
  ratios++;pivots++;
 }
}
console.log(JSON.stringify({wedge,orders,elim,pivots,ratios}));
