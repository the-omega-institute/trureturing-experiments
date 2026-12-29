const assert=require('node:assert/strict');
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function Q(a,b=1){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}assert(b!==0n);let d=gcd(a,b);return[a/d,b/d];}
const A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),N=a=>[-a[0],a[1]],S=(a,b)=>A(a,N(b)),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sq=a=>M(a,a),C=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0;},one=Q(1),eq=(a,b)=>assert.deepEqual(a,b);
assert(C(Q(25,16),Q(125,108))>0);
assert(C(sq(Q(19,6)),Q(10))>0);
assert(C(A(M(Q(1,2),S(one,Q(1,128))),M(Q(17,20),S(Q(1,8),Q(1,3072)))),Q(3,5))>0);
assert(C(M(Q(7,10),Q(2039,2048)),A(Q(3,5),Q(3,32)))>0);
let caps=0,half=0,colors=0,packing=0,small=0;
for(let den=3;den<=100;den++)for(let num=Math.ceil(5*den/3);num<=2*den;num++){
 const a=Q(num,den),q=D(one,a);assert(C(q,Q(3,5))<=0);
 assert(C(S(one,sq(q)),Q(16,25))>=0);half++;
 for(let tnum=1;tnum<12;tnum++){const t=Q(tnum,12),delta=S(one,t);if(C(t,Q(5,6))<=0&&C(t,Q(1,2))>=0){
  const left=sq(A(one,M(delta,Q(3,2)))),right=M(t,S(M(Q(2),t),M(delta,a)));assert(C(left,right)>0);caps++;
 }}
 for(let g=0;g<=3;g++){const gamma=Q(g,32);assert(C(A(D(one,a),gamma),M(Q(7,10),S(one,D(sq(gamma),Q(2)))))<0);small++;}
}
for(let m=3;m<=15;m++)for(let mask=0;mask<(1<<m);mask++){
 const c=Array.from({length:2*m},(_,i)=>i<m?!!(mask&(1<<i)):!(mask&(1<<(i-m))));
 let half=0,trans=0;for(let i=0;i<2*m;i++)if(c[i]!==c[(i+1)%(2*m)]){trans++;if(i<m)half++;}
 assert(half%2===1&&trans===2*half);if(trans<10)assert(trans===2||trans===6);colors++;
}
for(let w=1;w<=120;w++)for(let a=0;a<w;a++)for(let b=a+1;b<w;b++)for(let c=b+1;c<=w;c++){
 assert(2*Math.min(b-a,c-b)<=c-a&&c-a<=w);packing++;
}
console.log(JSON.stringify({caps,half,colors,packing,small}));
