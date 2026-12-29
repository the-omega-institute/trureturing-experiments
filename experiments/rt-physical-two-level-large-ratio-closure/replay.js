const assert=require('node:assert/strict');
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function Q(a,b=1){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}assert(b!==0n);let d=gcd(a,b);return[a/d,b/d];}
const A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),N=a=>[-a[0],a[1]],S=(a,b)=>A(a,N(b)),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sq=a=>M(a,a),C=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0;},eq=(a,b)=>assert.deepEqual(a,b),one=Q(1),zero=Q(0);
const qa=(a,b)=>[Q(a),Q(b)],plus=(a,b)=>[A(a[0],b[0]),A(a[1],b[1])],minus=(a,b)=>[S(a[0],b[0]),S(a[1],b[1])];
const mul=(a,b)=>[A(M(a[0],b[0]),M(Q(3),M(a[1],b[1]))),A(M(a[0],b[1]),M(a[1],b[0]))];
const v=[Q(-1,2),Q(1)],rhs=qa(3,-1);assert.deepEqual(minus(mul(v,v),rhs),[Q(1,4),zero]);
let caps=0,three=0,single=0,angles=0,edgePairs=0,bothLow=0;
for(let d=2;d<=100;d++)for(let n=1;n<d;n++){
 const t=Q(n,d);if(C(t,Q(1,2))<0)continue;
 if(C(sq(t),Q(3,4))<=0){
  // monotonic cap rhs on [1/2,sqrt(3)/2],
  // exact threshold gap above is the boundary contradiction.
  const r=M(t,S(M(Q(4),t),Q(2)));assert(C(r,Q(0))>=0);caps++;
 }else{
  const delta=S(one,t),L=D(delta,t);
  for(let i=1;i<10;i++){
   const near=Q(i,10),other=Q(10+i,10);
   if(C(other,Q(3,2))>=0)continue;
   const bound=A(A(near,other),M(L,M(near,other)));
   // bound<1+sqrt3 iff bound-1<sqrt3 (positive)
   const z=S(bound,one);assert(C(z,zero)<=0||C(sq(z),Q(3))<0);single++;
  }
 }
}
for(let a=0;a<=50;a++)for(let b=0;b<=50;b++){
 const u=Q(a,200),v=Q(b,200);assert(C(A(A(u,v),M(u,v)),one)<0);three++;
}
for(let full=24;full<=144;full+=12){
 const half=full/2,quarter=full/4,sixth=full/6,twelfth=full/12;
 for(let L=quarter+1;L<sixth*2;L++){
  const w=L-quarter;if(w<=1)continue;
  for(let a=0;a<w;a++)for(let b=a+1;b<w;b++){
   const gamma=b-a;assert(gamma<twelfth);edgePairs++;
   for(let y=0;y<=L;y++)if(Math.abs(y-a)<gamma){assert(Math.abs(y-b)<2*gamma);assert(Math.abs(y-b)<quarter);angles++;}
   for(let x=0;x<=L;x++)for(let y=0;y<=L;y++){
    if(Math.abs(x-y)<=quarter)continue;
    // Middle pair is negative: cannot be central or same edge.
    const left=x<w&&y>quarter,right=y<w&&x>quarter;assert(left||right);
    // If x left and y right, both cross angle comparisons reverse.
    if(left){assert(Math.abs(x-a)<twelfth);assert(y-b>sixth);
     assert(y-a>sixth);assert(Math.abs(x-b)<twelfth);
     // doubled midpoint coordinates: left offset < pi/6; right >pi/3 and <2pi/3
     assert(Math.abs(2*x-a-b)<2*twelfth);assert(2*y-a-b>2*sixth&&2*y-a-b<4*sixth);
     bothLow++;
    }
   }
  }
 }
}
console.log(JSON.stringify({thresholdGap:"1/4",caps,three,single,angles,edgePairs,bothLow}));
