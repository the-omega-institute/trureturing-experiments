// Deterministic enclosures for the midpoint entropy coefficients, in nats.
// Run: node --single-threaded --v8-pool-size=1 --max-old-space-size=44 tribonacci-midpoint-variance.js
const round = (x) => (Math.abs(x) + 1) * (2*Number.EPSILON);
const low = (x) => x - round(x);
const high = (x) => x + round(x);
const point = (x) => [x, x];
const around = (x) => [low(x), high(x)];
const zero = point(0), one = point(1), two = point(2);
function add(a,b) { return [low(a[0]+b[0]),high(a[1]+b[1])]; }
function sub(a,b) { return [low(a[0]-b[1]),high(a[1]-b[0])]; }
function neg(a) { return [-a[1],-a[0]]; }
function mul(a,b) {
  const x = a[0]*b[0], y = a[0]*b[1], z = a[1]*b[0], w = a[1]*b[1];
  return [low(Math.min(x,y,z,w)),high(Math.max(x,y,z,w))];
}
function div(a,b) {
  if (!(b[0]>0)) throw Error("nonpositive denominator " + b);
  return mul(a,[low(1/b[1]),high(1/b[0])]);
}
function sq(a) {
  const m = Math.max(Math.abs(a[0]),Math.abs(a[1]));
  const n = a[0]<=0 && a[1]>=0 ? 0 : Math.min(Math.abs(a[0]),Math.abs(a[1]));
  return [Math.max(0, low(n*n)),high(m*m)];
}
function power(a,d) {
  let b=one;
  for(let j=0;j<d;j++) b=mul(b,a);
  return b;
}
function clip(a,a0,a1) {
  const b=[Math.max(a[0],a0),Math.min(a[1],a1)];
  if (b[0]>b[1]) throw Error("empty interval");
  return b;
}
function seriesLog(x) {
  const t=(x-1)/(x+1), t2=t*t;
  let v=t, s=0;
  for(let j=0;j<18;j++) { s+=v/(2*j+1); v*=t2; }
  return 2*s;
}
// Power-of-two rescaling is exact. On [1,2] the omitted atanh tail is
// <= 2/(37*3**37*(1-1/9)). The finite sum has at most 53 multiplicative
// roundings per term and 18 additions. Together with the transformed argument
// its absolute error is below 100*2**-53 per evaluation. Even eight
// rescalings leave the total below the 1e-12 endpoint padding in ln().
const binaryLog2=seriesLog(2);
function logMid(x) {
  let k=0;
  while(x<1) { x*=2; k--; }
  while(x>=2) { x*=0.5; k++; }
  return seriesLog(x)+k*binaryLog2;
}
function ln(a) {
  if (a[0]<1/256 || a[1]>16) throw Error("log range " + a);
  return [low(logMid(a[0])-1e-12),high(logMid(a[1])+1e-12)];
}
const beta=around(1.8392867552141611), invBeta=div(one,beta);
const Lambda=power(beta,4), logLambda=ln(Lambda), invLambda=div(one,Lambda);
function certify(rho) {
  const half = rho === 0.5;
  const q = around(half ? 0.8164965809277260 : 0.5773502691896258);
  const Q2 = div(point(half ? 2 : 1), point(3));
  const A = half ? div(one,point(6)) : Q2;
  const c=sq(mul(point(.5),add(one,q))), b0=ln(two);
  const k4=half ? div(point(16),point(17)) : div(point(4),point(5));
  const a4=around(half ? 0.9701425001453319 : 0.8944271909999159);
  const lossBound = half ? 5 : 4;
  if (neg(ln(sub(one,add(c,A))))[1] >= lossBound) throw Error("loss bound");
  const h4a=mul(point(.5),sub(one,a4)), h4b=sub(one,h4a);
  const h4=mul(point(-2),add(mul(h4a,ln(h4a)),mul(h4b,ln(h4b))));
  const w=[one,sub(beta,one),invBeta], v=[one,invBeta,sq(invBeta)];
  const vw=add(one,add(mul(w[1],v[1]),mul(w[2],v[2])));
  const pi=w.map((wi,i)=>div(mul(wi,v[i]),vw));
  function evaluate(depth, panels, iterations) {
    // The reset states are A00, A(tt), C11, B(1,k), B(k,1), B11.
    const resetType=[0,0,2,1,1,1], universalType=[0,1,0,0,1,0];
    const resetEdges=[
      [[2,2,b0],[0,2,zero],[3,1,b0],[1,1,h4],[4,1,b0]],
      [[2,2,b0],[0,2,zero],[5,1,b0]],
      [[2,1,b0]]
    ];
    const resetMass=resetType.map(()=>zero);
    function prob(X,Y) {return div(mul(invLambda,w[Y]),w[X]);}
    const p=pi.map((_,X)=>pi.map((_,Y)=>prob(X,Y)));
    const resetProb=resetEdges.map((edges,X)=>edges.map(([i,n,r])=>
      [i,mul(point(n),p[X][resetType[i]]),r]));
    for(let X=0;X<3;X++) for(const [i,p,r] of resetProb[X]) {
      resetMass[i]=add(resetMass[i],mul(pi[X],p));
    }
    const base=[1], offset=[0];
    for(let k=0;k<depth;k++) {
      base.push(6*base[k]);
      offset.push(offset[k]+6*base[k]);
    }
    const size=offset[depth]+base[depth];
    const type=new Uint8Array(size);
    const next=new Int32Array(6*size);
    const levelWeights=[];
    for(let k=0;k<=depth;k++) {
      const bits=power(invLambda,k);
      levelWeights.push(resetMass.map((mass,i)=>pi.map((_,Y)=>
        div(mul(mul(mass,bits),w[Y]),w[resetType[i]]))));
    }
    const capWeights=pi.map((_,Y)=>div(mul(mul(beta,power(invLambda,depth)),w[Y]),vw));
    const vector=()=>new Float64Array(2*size);
    const put=(vec,i,x)=> {vec[2*i]=x[0]; vec[2*i+1]=x[1];};
    const get=(vec,i)=>[vec[2*i],vec[2*i+1]];
    const stationary=vector();
    const rewards=[vector(),vector(),vector(),vector()];
    let mass=zero;
    for(let k=0;k<=depth;k++) for(let i=0;i<(k===depth?1:6);i++) {
      for(let code=0;code<base[k];code++) {
        const s=offset[k]+i*base[k]+code;
        const Y=k===0 ? resetType[i] : universalType[code%6];
        type[s]=Y;
        const m=k===depth ? capWeights[Y] : levelWeights[k][i][Y];
        put(stationary,s,m);
        mass=add(mass,m);
        for(let e=0;e<6;e++) {
          next[6*s+e]=k>=depth-1 ?
            offset[depth]+(code%base[depth-1])*6+e :
            offset[k+1]+i*base[k+1]+code*6+e;
        }
      }
    }
    if (!(mass[0]<=1 && mass[1]>=1)) throw Error("stationary mass " + mass);
    const nodes=[0.1834346424956498,0.5255324099163290,0.7966664774136267,0.9602898564975363];
    const weights=[0.1813418916891810,0.1568533229389437,0.1111905172266872,0.0506142681451881];
    let summedHistoryWidths = zero;
    function node(y,weight) {
      const u=sq(y), us=mul(u,A), ua=mul(u,c), Qminus=sub(Q2,ua);
      const invU=div(one,u);
      const t4=div(sub(one,k4),sub(one,mul(u,k4)));
      const z0=clip(zero,0,1), z1=clip(one,0,1);
      const seed=[[z0,z0],[t4,t4],[z1,z1],[z1,k4],[k4,z1],[z1,z1]];
      function loss(x) {return mul(weight,mul(invU,neg(ln(sub(one,mul(u,x))))));}
      function update(z) {
        const a=mul(A,z), uaz=mul(us,z);
        const d=sub(one,uaz), D=sub(d,ua);
        return [
          clip(div(add(A,mul(Qminus,z)),D),0,1),
          clip(div(c,d),0,1),
          clip(a,0,1),
          clip(div(sub(one,a),d),0,1),
          clip(div(sub(sub(one,c),uaz),D),0,1)
        ];
      }
      // A single endpoint can survive each backward step in exactly five ways.
      // Monotonicity in the input lets its two extreme seeds bound any history.
      function historyWidths(level, left, right) {
        if (level === depth) {
          function width(fixed) {
            const atLeft = loss(add(fixed,mul(A,left)));
            const atRight = loss(add(fixed,mul(A,right)));
            const diff = sub(atLeft, atRight);
            return [0, Math.max(-diff[0],diff[1])];
          }
          summedHistoryWidths = add(summedHistoryWidths,add(width(c),mul(w[1],width(zero))));
          return;
        }
        const first = update(left);
        const last = update(right);
        for (let i=0;i<5;i++) historyWidths(level+1,first[i],last[i]);
      }
      historyWidths(0, z0, z1);
      function visit(i,k,code,L,R) {
        if ((i<6 && k<depth) || (i===6 && k===depth)) {
          const pos=offset[k]+(i===6 ? 0:i)*base[k]+code;
          const lA=mul(A,L), rA=mul(A,R);
          const losses=[loss(add(c,lA)),loss(lA),loss(add(c,rA)),loss(rA)];
          for(let a=0;a<4;a++) put(rewards[a],pos,add(get(rewards[a],pos),losses[a]));
        }
        if ((i<6 && k>=depth-1) || k>=depth) return;
        const [l0,l1,l2,l3,l4]=update(L);
        const [r0,r1,r2,r3,r4]=update(R);
        const child=code*6;
        visit(i,k+1,child,l0,l4);
        visit(i,k+1,child+1,l1,l3);
        visit(i,k+1,child+2,l2,z0);
        visit(i,k+1,child+3,r4,r0);
        visit(i,k+1,child+4,r3,r1);
        visit(i,k+1,child+5,z0,r2);
      }
      for(let i=0;i<6;i++) visit(i,0,0,...seed[i]);
      visit(6,0,0,point(.5),point(.5));
    }
    let halfWidth=0.25;
    for(let j=0;j<panels;j++, halfWidth*=0.5) {
      const half=halfWidth, center=point(1-3*half);
      for(let i=0;i<4;i++) for(const sign of [-1,1]) {
        const y=add(center,mul(point(sign*half),around(nodes[i])));
        node(y,mul(point(2*half),around(weights[i])));
      }
    }
    const rewardOf=[0,1,-1,2,3,-1];
    for(let s=0;s<size;s++) for(let j=0;j<4;j++) {
      const value=sub(mul(point(j%2===0?2:1),b0),get(rewards[j],s));
      put(rewards[j],s,[Math.max(0,Math.min(b0[0],value[0])),
                        Math.max(0,Math.min(b0[1],value[1]))]);
    }
    const g=vector();
    const resetG=resetProb.map(edges=>edges.reduce((sum,[i,pr,r])=>add(sum,mul(pr,r)),zero));
    let mean=zero, square=zero;
    for(let s=0;s<size;s++) {
      const X=type[s];
      let m=resetG[X], m2=zero;
      for(const [i,pr,r] of resetProb[X]) m2=add(m2,mul(pr,sq(r)));
      for(let e=0;e<6;e++) if(rewardOf[e]>=0) {
        const r=get(rewards[rewardOf[e]],s), pr=p[X][universalType[e]];
        m=add(m,mul(pr,r));
        m2=add(m2,mul(pr,sq(r)));
      }
      put(g,s,m);
      mean=add(mean,mul(get(stationary,s),m));
      square=add(square,mul(get(stationary,s),m2));
    }
    // h_m = sum of (P^j g - mean), j from zero to m-1.
    const gCentered=vector();
    for(let s=0;s<size;s++) put(gCentered,s,sub(get(g,s),mean));
    let h=vector(), work=vector();
    for(let j=0;j<iterations;j++) {
      const resetH=resetProb.map(edges=>edges.reduce((sum,[i,pr,r])=>
        add(sum,mul(pr,get(h,i))),zero));
      for(let s=0;s<size;s++) {
        const X=type[s];
        let value=add(get(gCentered,s),resetH[X]);
        for(let e=0;e<6;e++) {
          value=add(value,mul(p[X][universalType[e]],get(h,next[6*s+e])));
        }
        put(work,s,value);
      }
      [h,work]=[work,h];
    }
    let covariance=zero;
    const resetCov=resetProb.map(edges=>edges.reduce((sum,[i,pr,r])=>
      add(sum,mul(mul(pr,sub(r,mean)),get(h,i))),zero));
    for(let s=0;s<size;s++) {
      const X=type[s];
      let value=resetCov[X];
      for(let e=0;e<6;e++) {
        const r=rewardOf[e]>=0?get(rewards[rewardOf[e]],s):zero;
        value=add(value,mul(mul(p[X][universalType[e]],sub(r,mean)),get(h,next[6*s+e])));
      }
      covariance=add(covariance,mul(get(stationary,s),value));
    }
    let result=div(add(sub(square,sq(mean)),mul(two,covariance)),logLambda);
    const eta=mul(point(lossBound),add(div(two,point(43046721)),add(around(1e-14),point(4*halfWidth))));
    const rewardError=div(mul(mul(b0,add(one,mul(point(4),Lambda))),eta),logLambda);
    const samplingError=div(mul(mul(sq(b0),Lambda),
      power(sub(one,invLambda),iterations)),logLambda);
    // Integral errors from the two extreme seed functions for each history.
    const quadratureWidths = mul(mul(point(2*Number(5n**BigInt(depth))),add(one,w[1])),eta);
    const delta = mul(mul(two, mul(beta,power(invLambda,depth+1))),
                      add(summedHistoryWidths,quadratureWidths))[1];
    const historyError=div(mul(mul(b0,add(point(2*(1+depth)),mul(point(4),Lambda))),
      [0,delta]),logLambda);
    const totalError=add(add(rewardError,samplingError),historyError)[1];
    return {depth,size,iterations,panels, result, mass, mean, meanCoef:add(div(mean,logLambda),mul(div(add(eta,[0,delta]),logLambda),[-1,1])),
      varianceAtLagZero:sub(square,sq(mean)), covariance, delta,
      rewardError:rewardError[1],samplingError:samplingError[1],historyError:historyError[1],
      enclosure:add(result,[-totalError,totalError])};
  }


  function verifyConstants() {
    function ints(a,d) {
      const scale=10n**BigInt(d);
      const [l,r]=a.split(".");
      return BigInt(l)*scale+BigInt(r.padEnd(d,"0"));
    }
    function assert(x) {if(!x) throw Error("failed exact constant check");}
    const rootScale=10n**25n;
    const betaLo="1.8392867552141611325518525", betaHi="1.8392867552141611325518526";
    const polynomial=(x)=>x*x*x-rootScale*x*x-rootScale**2n*x-rootScale**3n;
    assert(polynomial(ints(betaLo,25))<0n && polynomial(ints(betaHi,25))>0n);
    const scale=10n**16n;
    const qLo=half ? "0.8164965809277259" : "0.5773502691896257";
    const qHi=half ? "0.8164965809277261" : "0.5773502691896259";
    const fourthLo=half ? "0.9701425001453318" : "0.8944271909999158";
    const fourthHi=half ? "0.9701425001453320" : "0.8944271909999160";
    assert(3n*ints(qLo,16)**2n < (half?2n:1n)*scale**2n && 3n*ints(qHi,16)**2n > (half?2n:1n)*scale**2n);
    assert((half?17n:5n)*ints(fourthLo,16)**2n < (half?16n:4n)*scale**2n && (half?17n:5n)*ints(fourthHi,16)**2n > (half?16n:4n)*scale**2n);
    for(const [box,lo,hi] of [[beta,betaLo,betaHi],[q,qLo,qHi],[a4,fourthLo,fourthHi]]) {
      // The gap from each binary endpoint to the parsed decimal exceeds one parsing ulp.
      assert(box[0]+Number.EPSILON<Number(lo) && Number(hi)+Number.EPSILON<box[1]);
    }
    const xs=["0.1834346424956498","0.5255324099163290","0.7966664774136267","0.9602898564975363"].map(a=>ints(a,16));
    const ws=["0.1813418916891810","0.1568533229389437","0.1111905172266872","0.0506142681451881"].map(a=>ints(a,16));
    assert(xs.every(x=>x>0n && x<scale) && ws.every(w=>w>0n));
    assert(2n*ws.reduce((s,w)=>s+w,0n)===scale);
    for(let k=0n;k<=14n;k+=2n) {
      const den=(k+1n)*scale**(k+1n);
      const residual=2n*(k+1n)*xs.reduce((s,x,i)=>s+ws[i]*x**k,0n)-scale**(k+1n);
      assert(-den<residual*10n**14n && residual*10n**14n<den);
    }
  }

  verifyConstants();
  const out=evaluate(6,26,200);
  const lower = half ? 0.0248686 : 0.0181475;
  const upper = half ? 0.0248794 : 0.0181584;
  if (!(lower < out.enclosure[0] && out.enclosure[1] < upper))
    throw Error("physical variance outside published bounds");
  if (!half && !(0.1362718 < out.meanCoef[0] && out.meanCoef[1] < 0.1362722))
    throw Error("endpoint mean outside published bounds");
  console.log(JSON.stringify({rho, states:out.size, delta:out.delta,
    historyError:out.historyError, quadratureError:out.rewardError,
    lagError:out.samplingError, meanCoefficient:out.meanCoef,
    varianceCoefficient:out.enclosure}));
}

certify(0.5);
certify(1);
