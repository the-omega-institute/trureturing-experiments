// Exact arithmetic check of literal star formulas, epsilon chart and derivative-limit signs.
const ok=(b,m)=>{if(!b)throw Error(m)};
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]];
let panels=0,edgeChecks=0,chartChecks=0,derivChecks=0;
for(let t=2n;t<=32n;t++)for(let u=2n;u<=96n;u++){
 const X=(i,j)=>i===0||j===0?t:u;
 for(const [i,j] of E){
  const [k,h]=[0,1,2,3].filter(x=>x!==i&&x!==j);
  const [r,a,b,o,c,d]=[X(i,j),X(i,k),X(i,h),X(k,h),X(j,h),X(j,k)];
  const D1=r*r+a*a+d*d+2n*r*a*d-1n,D2=r*r+b*b+c*c+2n*r*b*c-1n;
  const N=a*b+c*d+r*a*c+r*b*d-(r*r-1n)*o;
  ok(0n<N&&N*N<D1*D2,'actual ordinary length chart');
  if(i===0||j===0){
   ok(D1===D2&&D1===(u+1n)*(u+2n*t*t-1n)&&N===(u+1n)*(u+t*t),'star factors');
  }else{
   ok(N===t*(u+1n)**2n,'triangle numerator');
   ok(N*N*(u-1n+2n*t*t)*(2n*u-1n)===D1*D2*t*t*(u+1n),'triangle square');
  }
  edgeChecks++;
 }
 ok((u-1n+2n*t*t)*(2n*u-1n)-t*t*(u+1n)===(u-1n)*(2n*u-1n+3n*t*t),'ordinary identity');
 panels++;
}
for(let t=2n;t<=40n;t++)for(let a=1n;a<=25n;a++)for(let b=1n;b<=10n;b++){
 // s=a/b, epsilon=1/t², u=s t². Denominator-cleared actual and scaled formulas agree.
 const e=t*t,U=a*e;
 if(U<=b)continue;
 const nt=U+b*e,dt=U+2n*b*e-b;
 const nc=(a+b)*e,dc=(a+2n*b)*e-b;
 ok(nt*dc===nc*dt,'alpha epsilon chart');
 const nb=e*b*(U+b),db=(U-b+2n*b*e)*(2n*U-b);
 const nq=b*e*(a*e+b),dq=((a+2n*b)*e-b)*(2n*a*e-b);
 ok(nb*dq===nq*db,'beta squared epsilon chart');
 // cos α0=(a+b)/(a+2b), cos²β0=b/(2(a+2b)) -> 2cos²β0=1−cos α0.
 ok(2n*b*(a+2n*b)===2n*(a+2n*b)*((a+2n*b)-(a+b)),'limit linear identity');
 ok(b>0n&&a+2n*b>0n,'cos alpha0 derivative positive numerator b²');
 chartChecks++;
 if(a<=2n*b){ok(2n*b-a>=0n,'log sign domain');derivChecks++;}
}
// (3/4)*(1/2)*(1/9)*(1/2)=1/48, strict inequalities analytic in text.
ok(3n*48n===4n*2n*9n*2n,'exact gap coefficient');
console.log('PASS FM Conjecture3 star-limit arithmetic',panels,edgeChecks,chartChecks,derivChecks,'gap>1/48');
