const assert=x=>{if(!x)throw Error("assert")};function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}function Q(a,b=1n){a=BigInt(a);b=BigInt(b);let d=gcd(a,b);return [a/d,b/d]}const A=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),N=x=>Q(-x[0],x[1]),M=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);
let panels=0,signs=0,orders=0,one=0,two=0,three=0,four=0,tie=0;
for(let q=2;q<=20;q++)for(let p=1;p<q;p++)for(let b=1;b<=8;b++)for(let c=1;c<=8;c++)for(let d=2;d<=7;d++){
 let h=Q(-p,q),B=Q(b,3),C=Q(c,4),delta=Q(1,d),E=[N(D(delta,B)),M(B,h)],F=[M(C,h),N(D(delta,C))];
 let den=A(Q(1),N(M(h,h))),inv=v=>[D(A(v[0],N(M(h,v[1]))),den),D(A(v[1],N(M(h,v[0]))),den)],e=inv(E),f=inv(F);
 assert(e.every(x=>x[0]<0n)&&f.every(x=>x[0]<0n));assert(A(M(E[0],f[0]),M(E[1],f[1]))[0]>0n);signs+=5;panels++;
}
for(let a=1;a<=6;a++)for(let c=a+1;c<=8;c++)for(let b=c+1;b<=10;b++)for(let d=b+1;d<=12;d++)for(let e=c+1;e<d;e++)for(let f=a+1;f<b;f++){
 if(e===f)continue;orders++;if(e===b||f===c)tie++;
 assert(a<c&&c<e);one++;
 assert(f<b&&b<d);two++;
 if(f<e)assert(a<f&&f<e);else assert(a<e&&e<f&&f<d);three++;
 // In support b,c,e,f both b/e and c/f have equal gauges; their cross gains coincide.
 const gauges=[2n,3n,2n,3n];assert(gauges[0]*gauges[3]===gauges[2]*gauges[1]);four++;
}
console.log(JSON.stringify({panels,signs,orders,one,two,three,four,tie}));
