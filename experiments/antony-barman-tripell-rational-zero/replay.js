// Exact algebraic certificates for Tripell rational-twisted-zero rigidity
const assert=(x,m)=>{if(!x)throw Error(m)};
const mod=(x,m)=>(x%m+m)%m;
const pw=(x,n,p)=>{let r=1n;while(n){if(n&1n)r=r*x%p;x=x*x%p;n>>=1n}return r};
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
const P=(b,x)=>x*x*x-2n*x*x-b*x-1n;
let panels=[];
for(const [b,p,roots,sq,cube,disc] of [[1n,103n,[44n,76n,88n],[102n,1n,102n],[46n,1n,56n],-87n],[2n,193n,[94n,132n,162n],[192n,192n,1n],[1n,108n,84n],-83n]]){
  for(let d=2n;d*d<=p;d++)assert(p%d!==0n,"prime");
  assert(P(b,1n)!==0n&&P(b,-1n)!==0n,"no rational roots");
  assert(P(b,2n)<0n&&P(b,3n)>0n,"real root in (2,3)");
  let D=4n*b*b+4n*b*b*b-32n-27n-36n*b;
  assert(D===disc&&D<0n,"discriminant");
  assert(gcd(4n+3n*b,-D)===1n,"derivative common ideal contradiction");
  // discriminant quadratic field not Q(sqrt(-3)): (-disc)/3 is not rational square.
  assert((-D)%3n!==0n ? gcd(-D,3n)===1n : (25n<(-D)/3n&&(-D)/3n<36n), "quadratic square class: v3 odd or ratio between squares");
  assert(roots.every(x=>mod(P(b,x),p)===0n),"split roots");
  assert(new Set(roots.map(String)).size===3,"distinct roots");
  assert(roots.every(x=>mod(3n*x*x-4n*x-b,p)!==0n),"simple roots");
  assert(roots.every((x,i)=>pw(x,(p-1n)/2n,p)===sq[i]),"square characters");
  assert(roots.every((x,i)=>pw(x,(p-1n)/3n,p)===cube[i]),"cube characters");
  assert(new Set(cube.map(String)).size===3,"all pairwise ratios noncubes");
  assert(sq.some(x=>x!==1n)&&cube.some(x=>x!==1n),"square/cube nonpower");
  panels.push({b:String(b),p:String(p),roots:roots.map(String),sq:sq.map(String),cube:cube.map(String),disc:String(D)})
}
assert(33n**4n>3n*25n**4n,"exact fourth power bound");
assert(33n**3n-25n**3n<33n*25n**2n,"equivalent gamma squared minus inverse bound");
assert(1089n*33n-25n*625n===20312n,"trace interval numerator");
assert(20312n<20625n,"trace interval width");
console.log(JSON.stringify({panels,traceBound:"20312/20625",fourthPowerGap:String(33n**4n-3n*25n**4n)}));
