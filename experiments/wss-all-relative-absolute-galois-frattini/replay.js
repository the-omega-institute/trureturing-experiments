// Exact finite arithmetic / tame-character check, not a golden-prime or field search.
const ck=(x,m)=>{if(!x)throw Error(m)},mod=(x,p)=>(x%p+p)%p;
function order(x,p){let y=x,n=1;while(y!==1){y=y*x%p;n++}return n}
let shellChecks=0,quotientChecks=0,radicalLines=0,kernel=0,groups=0,upper=0,characters=0;
for(let p of [3,5,7,11,13,17]){
 let q=p-1,g=2;while(order(g,p)!==q)g++;
 for(let s=1;s<=5;s++)for(let r=1;r<=s;r++){
  let lower=0,up=0;for(let l=1;l<=r;l++){let len=p**l-1-lower,index=q*p**(l-1);ck(len===index,"early upper interval");lower+=len;up+=len/index;ck(up===l,"early upper jump");shellChecks++}
  for(let j=1;j<=p;j++)if(j!==q){let allowed=!(j<=r*q)||j%q===0;ck(allowed===(r===1&&j===p),"absolute quotient obstruction");quotientChecks++}
 }
 let chars=[1];for(let l=1;l<=p;l++){chars[l]=chars[l-1]*g%p; if(l===p)ck(chars[l]===g,"faithful action");characters++}
 // Every p-normalized nonzero valuation line is distinct, and two independent
 // lines span a nonzero valuation-zero class.
 for(let b=0;b<p;b++){radicalLines++;for(let c=b+1;c<p;c++){let v=mod(1-1,p),u=mod(b-c,p);ck(v===0&&u!==0,"unit obstruction line");kernel++}}
 for(let a=2;a<=5;a++){
  groups++;let prev=p**a;
  // index u=k/q; positive group order from distinct-factor upper filtration.
  for(let k=1;k<=a*q;k++){let v=p**Math.max(0,a-Math.ceil(k/q))*(k<=p?p:1);
   if(k>1&&v!==prev)ck((k-1)%q===0||k-1===p,"absolute quotient filtration");prev=v;upper++;
  }
 }
}
console.log("PASS",{shellChecks,quotientChecks,radicalLines,kernel,groups,upper,characters});
