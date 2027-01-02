'use strict';
const assert=(b)=>{if(!b)throw Error('assertion')};
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
const norm=a=>dot(a,a);
const a=[20n,40n,40n,60n], b=[30n,30n,30n,90n], c=[30n,30n,90n,90n];
const u=[6n,6n,6n,12n],v=[6n,6n,18n,0n],w=[12n,18n,0n,0n],D=60n;
for(const [x,n,den] of [[a,2n,1n],[b,3n,1n],[c,5n,1n],[u,7n,100n],[v,11n,100n],[w,13n,100n]])assert(norm(x)*den===n*D*D);
const z=0n;
const blocks=[[],[],[],[],[],[]];
for(let h=0;h<4;h++){
 const A=a[h],B=b[h],C=c[h],U=u[h],V=v[h],W=w[h];
 blocks[0].push([A,z,z,z,z,z,z,z,z]);
 blocks[1].push([z,z,z,z,B,z,z,z,z]);
 blocks[2].push([A,z,z,z,B,z,z,z,C]);
 blocks[3].push([A,U,z,U,B,z,z,z,C]);
 blocks[4].push([A,z,V,z,B,z,V,z,C]);
 blocks[5].push([A,z,z,z,B,W,z,W,C]);
}
let gram=0,psd=0;
const coeff=[[1n,0n,0n,0n,0n,0n],[0n,1n,0n,0n,0n,0n],[1n,1n,1n,0n,0n,0n],[1n,1n,1n,1n,0n,0n],[1n,1n,1n,0n,1n,0n],[1n,1n,1n,0n,0n,1n]];
const weight=[200n,300n,500n,14n,22n,26n];
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 let actual=0n;for(let h=0;h<4;h++)actual+=dot(blocks[i][h],blocks[j][h]);
 const expected=dot(coeff[i].map((x,k)=>x*weight[k]),coeff[j]);
 assert(100n*actual===expected*D*D);gram++;
}
for(let i=0;i<6;i++)for(const x of blocks[i]){
 const [A,U,V,,B,W,,,C]=x;
 const det=A*B*C+2n*U*V*W-A*W*W-B*V*V-C*U*U;
 for(const m of [A,B,C,A*B-U*U,A*C-V*V,B*C-W*W,det]){
  assert(i>=2?m>0n:m>=0n);psd++;
 }
}
const H=[2n,3n,7n],G=[3n,5n,11n],coeffQ=[[1n,1n,2n,0n],[1n,2n,3n,1n],[8n,3n,2n,0n]],denQ=[2n,3n,7n];
for(let i=0;i<3;i++)assert(H[i]*norm(coeffQ[i])===G[i]*denQ[i]**2n);
// Full four-copy orthogonal complement construction: rational diagonal metric.
let ext=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 let t=0n;for(let k=0;k<4;k++)for(let s=0;s<3;s++)t+=H[s]*(s===i?coeffQ[i][k]:0n)*(s===j?coeffQ[j][k]:0n);
 assert(t===(i===j?G[i]*denQ[i]*denQ[j]:0n));ext++;
}
// Rational reflections on the abstract complement, metric diag(2,3,7),
// along normals (P,Q,0) tending projectively to (sqrt2,1,0) by Pell.
let p=1n,q=1n,reflect=0;
for(let t=0;t<12;t++){
 const N=[p,q,0n], L=N.reduce((s,x,i)=>s+H[i]*x*x,0n);
 const R=H.map((_,i)=>H.map((h,j)=>(i===j?L:0n)-2n*N[i]*h*N[j]));
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){
  let s=0n;for(let k=0;k<3;k++)s+=R[k][i]*H[k]*R[k][j];
  assert(s===(i===j?H[i]*L*L:0n));reflect++;
 }
 assert(p*p-2n*q*q===(t%2===0?-1n:1n));[p,q]=[p+2n*q,p+q];
}
console.log('PASS', {gram,psd,ext,reflect,spheres:6,pell:12});

const second=[[],[],[],[],[],[],[]];
for(let h=0;h<4;h++){
 const A=a[h],C=c[h],V=v[h],W=w[h];
 second[0].push([0n,0n,0n,0n,0n,0n,0n,0n,C]);
 second[1].push([A,0n,0n,0n,0n,0n,0n,0n,C]);
 second[2].push([0n,0n,0n,0n,A,0n,0n,0n,C]);
 second[3].push([A,0n,0n,0n,A,0n,0n,0n,0n]);
 second[4].push([A,A,0n,A,A,0n,0n,0n,0n]);
 second[5].push([A,0n,V,0n,A,0n,V,0n,C]);
 second[6].push([A,0n,0n,0n,A,W,0n,W,C]);
}
const c2=[[0n,0n,1n,0n,0n,0n],[1n,0n,1n,0n,0n,0n],[0n,1n,1n,0n,0n,0n],[1n,1n,0n,0n,0n,0n],[1n,1n,0n,1n,0n,0n],[1n,1n,1n,0n,1n,0n],[1n,1n,1n,0n,0n,1n]];
const w2=[200n,200n,500n,400n,22n,26n];
let g2=0,p2=0;
for(let i=0;i<7;i++)for(let j=0;j<7;j++){
 let actual=0n;for(let h=0;h<4;h++)actual+=dot(second[i][h],second[j][h]);
 assert(100n*actual===dot(c2[i].map((x,k)=>x*w2[k]),c2[j])*D*D);g2++;
}
for(let i=0;i<7;i++)for(const x of second[i]){
 const [A,U,V,,B,W,,,C]=x, det=A*B*C+2n*U*V*W-A*W*W-B*V*V-C*U*U;
 for(const m of [A,B,C,A*B-U*U,A*C-V*V,B*C-W*W,det]){assert(i>=5?m>0n:m>=0n);p2++;}
}
console.log('PASS calibrated distinct kernels',{g2,p2});
