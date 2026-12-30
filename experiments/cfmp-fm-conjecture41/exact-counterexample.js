// Exact BigInt replay of the original-edge cosine certificate, no floating point.
const E=[[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]], t=2n,u=500n;
const x=E.map(([a,b])=>a===0||b===0?t:u);
const X=(a,b)=>x[E.findIndex(([c,d])=>(a===c&&b===d)||(a===d&&b===c))];
const ok=(x,msg)=>{if(!x)throw Error(msg)};
let star=0,tri=0;
for(const [i,j] of E){
  const [k,h]=[0,1,2,3].filter(a=>a!==i&&a!==j);
  const [r,a,b,o,c,d]=[X(i,j),X(i,k),X(i,h),X(k,h),X(j,h),X(j,k)];
  const D1=r*r+a*a+d*d+2n*r*a*d-1n,D2=r*r+b*b+c*c+2n*r*b*c-1n;
  const N=a*b+c*d+r*a*c+r*b*d-(r*r-1n)*o;
  ok(r>=t&&t>1n,'actual lower edge bound');
  ok(D1>0n&&D2>0n&&N>0n&&N*N<D1*D2,'ordinary positive cosine');
  if(i===0||j===0){
    ++star; ok(D1===D2&&N*(u+2n*t*t-1n)===D1*(u+t*t),'actual star cosine');
  }else{
    ++tri; ok(N*N*(u-1n+2n*t*t)*(2n*u-1n)===D1*D2*t*t*(u+1n),'actual triangle cosine squared');
  }
}
ok(star===3&&tri===3,'literal multiplicities');
const Gdet=(u+1n)**2n*(1n-2n*u-3n*t*t);
ok(Gdet<0n,'ordinary Gram determinant');
const A=u+t*t,B=u+2n*t*t-1n;
ok(A===504n&&B===507n&&B*B-A*A===3033n,'star ratio');
ok(81n*(B*B-A*A)<B*B,'strict sin alpha <1/9');
ok(2n*t*t*9n===8n*(2n*t-1n)**2n,'regular double cosine -1/9');
console.log('PASS Frigerio-Moraschini Conjecture 4.1 actual counterexample',star,tri,Gdet.toString(),(81n*(B*B-A*A)).toString(),(B*B).toString());
