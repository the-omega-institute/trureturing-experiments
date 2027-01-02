const mod=(a,m)=>(a%m+m)%m;
function inv(a,m){let a0=mod(a,m),b=m,x=1n,y=0n;while(b){let q=a0/b;[a0,b]=[b,a0-q*b];[x,y]=[y,x-q*y]}if(a0!==1n)throw Error('unit');return mod(x,m)}
const pow=(x,j,m)=>{let y=1n;for(let k=0;k<j;k++)y=y*x%m;return y};
const eq=(a,b,m)=>{if(mod(a-b,m)!==0n)throw Error('identity '+[a,b,m])};
let rows=0,rec=0,even=0;
for(const pn of [101,103,107,109,113,127]) {
 let p=BigInt(pn),m=p**3n, c=pn%5===1||pn%5===4?1:2,o=c===1?0:1;
 let cs=[];for(let x=2;3*x<pn;x+=2)if(5*x>pn)cs.push(BigInt(x));
 let tw=[];for(let x=-pn;x<pn;x++)if(x%2===0&&5*Math.abs(x)<pn)tw.push(BigInt(x));
 let l=cs[0],a3=p*inv(3n,m)%m;
 function E(x,j) {
   let D=0n;for(let [d,h,off,sg] of [[3,1,0,1],[5,c,o,-1]])for(let k=-x-1;k<=x+1;k++){
   if(mod(BigInt(k-x-off),2n)!==0n)continue;
   let den=Math.abs(d*k-h);if(den>=d*x)continue;
   D+=BigInt(sg)*pow(BigInt(d)*inv(BigInt(den),m)%m,j,m);}
   let G=0n,z=BigInt(x),s=j%2===1?1n:-1n;
   for(let t of cs){G+=s*pow(inv(t-a3-z,m),j,m)+pow(inv(t-a3+z,m),j,m)}
   for(let t of tw)G+=2n*p*inv(15n,m)*BigInt(j)*s*pow(inv(t-z,m),j+1,m);
   return mod(D-G,m);
 }
 let C=E(1,1),coef=8n*inv(225n,p)%p;
 const qu=(z)=>mod(2n*(pow(inv(l-2n-z,p),3,p)-pow(inv(l+z,p),3,p)),p);
 const qd=(z)=>mod(6n*(pow(inv(l-2n-z,p),4,p)+pow(inv(l+z,p),4,p)),p);
 eq(E(1,2)/p**2n,coef*inv(2n,p)*qd(-1n),p);
 for(let a=1;3*a<2*pn;a+=2){
  let A=E(a,1),B=E(a,2),D4=E(a,4);
  eq(A,C,p**2n);eq(B,0n,p**2n);eq(D4,0n,p**2n);rows++;even++;
  if(3*(a+2)<2*pn){eq((E(a+2,1)-A)/p**2n,-coef*qu(BigInt(a)),p);eq((E(a+2,2)-B)/p**2n,coef*qd(BigInt(a)),p);rec+=2;}
 }
}
text({rows,rec,even});
