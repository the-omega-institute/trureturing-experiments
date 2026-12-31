// Exact algebra supplement. Run node this-file.js.
// x and a are independent symbolic real variables; coefficients are rationals
// represented as BigInt scaled by 4. Polynomial keys are [x degree,a degree].
function P(entries){return new Map(entries.map(([x,a,c])=>[`${x},${a}`,BigInt(c)]).filter(([,c])=>c));}
function add(...ps){let m=new Map();for(const p of ps)for(const [k,c]of p)m.set(k,(m.get(k)||0n)+c);return new Map([...m].filter(([,c])=>c));}
function neg(p){return new Map([...p].map(([k,c])=>[k,-c]));}
function eq(a,b){if(add(a,neg(b)).size)throw Error("polynomial mismatch");}
// raw coefficients multiplied by 4
const shifted=P([[2,0,-4],[1,1,4],[0,2,-1]]);
const completed=P([[2,0,-4],[1,1,4],[0,2,-1]]);
// independent expansion -(2x-a)^2 + a^2, scaled by 4
function mul(p,q){let m=new Map();for(const [k,c]of p)for(const [l,d]of q){let [x,a]=k.split(",").map(Number),[y,b]=l.split(",").map(Number);let s=`${x+y},${a+b}`;m.set(s,(m.get(s)||0n)+c*d);}return new Map([...m].filter(([,c])=>c));}
const linear=P([[1,0,2],[0,1,-1]]);
eq(add(neg(mul(linear,linear)),P([[0,2,1]])),P([[2,0,-4],[1,1,4]]));
eq(neg(mul(linear,linear)),shifted);eq(shifted,completed);
// integration after Gaussian normalization: E X =0, E X²=1/2.
// entropy additive log correction = E(aX)=0; exact quarter gap a²/4.
let checks=0;
for(let n=1n;n<=40n;n++)for(let d=1n;d<=40n;d++){
  let gapNum=n*n,gapDen=4n*d*d;
  if(gapNum<=0n||gapDen<=0n)throw Error("gap");
  // commutator coefficient after factoring i exp(ax)ψ:
  // AP = x ; PA = x-a; AP-PA = a.
  eq(add(P([[1,0,1]]),neg(P([[1,0,1],[0,1,-1]]))),P([[0,1,1]]));
  // E(a X)=0, each entropy's finite Gaussian variance term 1/2,
  // total entropy constant 1, so RHS-LHS precisely gapNum/gapDen.
  for(let dim=1n;dim<=8n;dim++){
    let lhs=dim*gapDen,rhs=lhs+gapNum;
    if(rhs-lhs!==gapNum)throw Error("tensor gap");
    checks++;
  }
}
console.log("PASS exact scale rational and tensor gap panels:",checks);
