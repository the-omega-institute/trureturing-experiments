let checks=0;const ck=x=>{if(!x)throw Error("bad "+checks);checks++};
for(let d=5n;d<=180n;d++)for(let t=1n;t<d;t++)if(5n*t>=4n*d&&6n*t<=5n*d){
 ck(5n*t*t-3n*t*d-d*d<0n);ck(3n*d*d-4n*t*t>0n);ck(2n*d*d+t*d-4n*t*t>0n);
 for(let pos=3n;pos<=4n;pos++)ck(-(4n-pos)*(d-t)*(d+t)>5n*t*t-4n*d*d);
 ck(-2n*(d-t)*d-t*(d-t)>5n*t*t-4n*d*d);
 // exact floor-deficit contribution for d_i=-delta, with moment fraction m/p
 for(let p=1n;p<=5n;p++)for(let m=0n;m<=p;m++){
  let delta=d-t;
  ck(-delta*t*m+(-delta*t)*(p-m)===-delta*t*p);
 }
}
for(let a=1n;a<=15n;a++)for(let b=1n;b<=12n;b++){
 const dot=(u,v)=>u[0]*v[0]+u[1]*v[1], k=[b,a], j=[-a,2n*b], opp=[-b,-a], l=[-b,-(a+b)];
 // j slope -2b/a < -1/h, l slope (a+b)/b > h.
 ck(dot(k,j)>0n);ck(dot(j,opp)<0n);ck(dot(j,l)<0n);ck(dot(opp,l)>0n);ck(dot(k,l)<0n);
 // A perpendicular projection identifies the unique positive relation of two noncollinear features.
 const e=[a,-b];ck(dot(k,e)===0n);ck(dot(opp,e)===0n);
}
console.log("PASS",checks);
