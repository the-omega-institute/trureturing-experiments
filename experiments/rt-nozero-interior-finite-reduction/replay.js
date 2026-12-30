let n=0;const ck=b=>{if(!b)throw Error("bad "+n);n++};
for(let den=2n;den<=40n;den++)for(let num=1n;num<den;num++){
 const T=num,D=den,delta=D-T;
 for(let g=4n;g<=12n;g++) {
   const N=g*(g-1n)/2n;
   // universal class polynomial tested by exact sign against chosen threshold
   const p=(g+N-2n)*T*T+2n*T*D-N*D*D;
   if(4n*T<=3n*D) ck(p<=0n);
   if(g>=5n && 13n*T*T+2n*T*D<=10n*D*D)ck(p<=0n);
   if(7n*T>=4n*D){
      const F=j=>j*(j+2n)*T*T-4n*j*T*D;
      for(let j=2n;j<g;j++)ck(F(j+1n)>=F(j));
      ck(F(2n)===-8n*T*delta);
   }
 }
}
for(let a=1n;a<=15n;a++)for(let b=1n;b<=12n;b++){
 // Weighted C sum exact with t integer denominator 100.
 const ns=[a,b,a+b],N=ns.reduce((x,y)=>x+y),w=[[2n,1n],[-1n,2n],[0n,-1n]],dot=(x,y)=>x.reduce((z,v,i)=>z+v*y[i],0n);
 const weighted=[0,1].map(k=>ns.reduce((v,q,i)=>v+q*w[i][k],0n));
 let C=0n;for(let i=0;i<3;i++)for(let j=0;j<3;j++)C+=ns[i]*ns[j]*(100n*(1n+dot(w[i],w[j]))-97n);
 ck(C===3n*N*N+100n*dot(weighted,weighted));
}
console.log("PASS",n);
