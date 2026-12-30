const ok=(x,msg)=>{if(!x)throw Error(msg)};const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
let panels=0,targets=0,missing=0,multiplicityTests=0,carrierPanels=0,marginChecks=0;
function coin(a,b,m){for(let y=0;y*b<=m;y++)if((m-y*b)%a===0)return true;return false}
function pred(a,b,k,m){return coin(a,b,m)&&k*m>=b-gcd(b,m)}
function brute(a,b,k,l,m){let M=k*a+l*b, hits=new Uint8Array(M+1);for(let x=0;x<=k*m;x++)for(let y=0;y<=l*m;y++){let z=a*x+b*y;if(z%m===0)hits[z/m]=1}let pass=true;for(let c=1;c<M;c++){targets++;if(!hits[c]){pass=false;missing++}}return pass}
for(let b=1;b<=13;b++)for(let a=1;a<=b;a++)if(gcd(a,b)===1)for(let k=1;k<=4;k++)for(let l=1;l<=3;l++){
 let bound=Math.max(b+3,Math.min(44,(a-1)*(b-1)+3));
 for(let m=1;m<=bound;m++){ok(brute(a,b,k,l,m)===pred(a,b,k,m),"formula "+[a,b,k,l,m]);panels++}
 let sat=true;for(let m=1;m<=b;m++)if(coin(a,b,m)&&!pred(a,b,k,m))sat=false;
 ok(sat===(k*a>=b-1),"multiplicity threshold");multiplicityTests++;
}
function eg(a,b){if(!b)return[1,0];let [u,v]=eg(b,a%b);return[v,u-Math.floor(a/b)*v]}
for(let b=2;b<=7;b++)for(let a=1;a<b;a++)if(gcd(a,b)===1)for(let k=1;k<=3;k++)for(let l=1;l<=2;l++){
 const cols=Array(k).fill(a).concat(Array(l).fill(b)),M=k*a+l*b;let [u,v]=eg(a,b);ok(a*u+b*v===1,"Bezout");
 for(let c of [...new Set([1,Math.floor(M/2),M-1])]){
  const sig=cols.map((_,i)=>i===0?u*c:i===k?v*c:0);
  let off=0,rows=[];
  for(let i=0;i<cols.length;i++){let d=cols[i],n=Math.max(2,d);
   for(let j=0;j<n;j++){rows.push([off+j,off+j,j<d?1:0,c,M*sig[i]]);rows.push([off+j,off+(j+1)%n,0,M-c,M*(1-sig[i])]);}
   if(i)rows.push([off-1,off,0,M,M]);off+=n;
  }
  ok(new Set(rows.map(r=>r.slice(0,3).join(","))).size===rows.length,"unique sparse carrier");
  for(let p=0;p<3;p++)for(let j of new Set(rows.map(r=>r[p]))){let x=0,y=0;for(let r of rows)if(r[p]===j){x+=r[3];y+=r[4]}ok(x===y&&x>0,"marginal");marginChecks++}
  ok(rows.every(r=>r[3]>0),"strict");carrierPanels++;
 }
}
console.log(JSON.stringify({panels,targets,missing,multiplicityTests,carrierPanels,marginChecks}));
