let checks=0;const ck=b=>{if(!b)throw Error("failed "+checks);checks++};
// exact endpoint and strict monotonicity on [4/5,5/6]
ck(13n*16n+2n*4n*5n-10n*25n===-2n);
ck(23n*25n+4n*5n*6n-20n*36n===-25n);
ck(25n<3n*11n);
for(let d=5n;d<=200n;d++)for(let t=1n;t<d;t++)if(5n*t>=4n*d&&6n*t<=5n*d){
 let f=j=>j*j*t*t-4n*j*t*d;
 ck(f(2n)===4n*t*t-8n*t*d);
 for(let j=2n;j<5n;j++)ck(f(j+1n)>=f(j));
 ck(23n*t*t+4n*t*d-20n*d*d<0n);
}
// proportional affine columns and price extreme triangle in rational data
for(let a=1n;a<=20n;a++)for(let b=1n;b<=15n;b++){
 let x=a,y=a+b,u=b,v=2n*b;
 ck((1n+x*u)*(1n+y*v)-(1n+x*v)*(1n+y*u)===(y-x)*(v-u));
 ck((1n+x*u)*(1n+y*u)===(1n+x*u)*(1n+y*u));
}
console.log("PASS",checks);
