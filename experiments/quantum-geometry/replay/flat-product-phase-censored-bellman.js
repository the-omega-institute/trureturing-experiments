'use strict'
const assert = require('node:assert/strict')
const { createHash } = require('node:crypto')
// Total hit probability is at most 8/25. Weighted differences are exact
// Numbers even at grid size 2^27, since (8/25)*2^54 is below 2^53.
const adverseReadout = process.argv[2] === '--adverse-56'
const SCALE = 2 ** (adverseReadout ? 27 : 26)
const S = BigInt(SCALE)
const ppm = adverseReadout ? 56n : 0n
const normalizer = 4000000n
const high = [1n, 1n, 2n, 2n, 2n, 2n].map(k => 224000n - k * ppm)
const low = high.map(w => 320000n - w)
const FLIPS = Array.from({length: 8}, (_, h) => {
  const x = h & 1, y = (h >> 1) & 1, c = h >> 2
  return x | (y << 1) | ((x ^ c) << 2) | ((y ^ c) << 3) | (c << 4)
})
const CLASS = FLIPS.map((_, h) => {
  return ((h ^ (h >> 1) ^ (h >> 2)) & 1) === 0 ? 1n : -1n
})
const reps = Array.from({length: 32}, (_, support) =>
  Array.from({length: 32}, (_, mask) =>
    Math.min(...FLIPS.map(flip => (mask ^ flip) & support))))
const distinct = reps.map(row => [...new Set(row)].sort((a,b) => a-b))
const swapMask = mask => ((mask & 5) << 1) | ((mask & 10) >> 1) | (mask & 16)

// x=12, y=03, b=13=x*c, a=02=y*c, c=23. z=01 is independent.
function geometry(caps) {
  const [shared, , companion, , bridge] = caps
  const nPairs = (shared + 1) * (companion + 1)
  const dimensions = nPairs * nPairs * (bridge + 1)
  assert(dimensions <= (adverseReadout ? 1_100_000 : 1_000_000))
  const ids = new Uint32Array(32 * dimensions)
  ids.fill(0xffffffff)
  const mag = [], masks = []
  function index(pair1, pair2, c, mask) {
    return 32 * ((bridge + 1) * (nPairs * pair1 + pair2) + c) + mask
  }
  function locate(m, mask) {
    let p1 = (companion + 1) * m[0] + m[2]
    let p2 = (companion + 1) * m[1] + m[3]
    if (p1 > p2) {
      ;[p1,p2] = [p2,p1]
      mask = swapMask(mask)
    }
    const support = (p1 >= companion + 1 ? 1 : 0) |
      (p2 >= companion + 1 ? 2 : 0) |
      (p1 % (companion + 1) ? 4 : 0) |
      (p2 % (companion + 1) ? 8 : 0) | (m[4] ? 16 : 0)
    return ids[index(p1, p2, m[4], reps[support][mask])]
  }
  for (let p1 = 0; p1 < nPairs; p1++) {
    for (let p2 = p1; p2 < nPairs; p2++) {
      for (let c = 0; c <= bridge; c++) {
        const m = [Math.floor(p1/(companion+1)), Math.floor(p2/(companion+1)),
          p1 % (companion+1), p2 % (companion+1), c]
        const support = m.reduce((a,j,i) => a | (j ? 1 << i : 0), 0)
        for (const mask of distinct[support]) {
          ids[index(p1, p2, c, mask)] = mag.length
          mag.push(m)
          masks.push(mask)
        }
      }
    }
  }
  const N = mag.length, K = caps[5]+1
  assert(N * K <= (adverseReadout ? 30_000_000 : 24_000_000), `state budget: ${N*K}`)
  const target = Array.from({length: 10}, () => new Uint32Array(N))
  const weight = Array.from({length: 10}, () => new Uint32Array(N))
  const terminal = new Uint32Array(N*K)
  const maxCap = Math.max(...caps)
  const pHigh = high.map(w => Array.from({length: maxCap+1}, (_,j) => w ** BigInt(j)))
  const pLow = low.map(w => Array.from({length: maxCap+1}, (_,j) => w ** BigInt(j)))
  const zHighPowers = pHigh[5], zLowPowers = pLow[5]
  const zPos = new Uint32Array(K), zNeg = new Uint32Array(K)
  for (let z=0; z<K-1; z++) {
    zPos[z] = Number(S*(2n*high[5]*zHighPowers[z]+2n*low[5]*zLowPowers[z])/(normalizer*(zHighPowers[z]+zLowPowers[z])))
    zNeg[z] = Number(S*(2n*low[5]*zHighPowers[z]+2n*high[5]*zLowPowers[z])/(normalizer*(zHighPowers[z]+zLowPowers[z])))
  }
  for (let i = 0; i < N; i++) {
    const m = mag[i], mask = masks[i]
    assert.equal(locate(m,mask), i)
    let mass = 0n, category = 0n
    const plus = Array(5).fill(0n)
    for (let h = 0; h < 8; h++) {
      let l = 1n
      for (let e = 0; e < 5; e++) {
        l *= ((FLIPS[h] ^ mask) & (1 << e) ? pLow[e] : pHigh[e])[m[e]]
      }
      mass += l
      category += CLASS[h] * l
      for (let e = 0; e < 5; e++) if (!(FLIPS[h] & (1 << e))) plus[e] += l
    }
    if (category < 0n) category = -category
    for (let z=0; z<K; z++) {
      terminal[i*K+z] = Number(
        S*category*(zHighPowers[z]-zLowPowers[z])/(mass*(zHighPowers[z]+zLowPowers[z])))
    }
    for (let e = 0; e < 5; e++) {
      const bit = 1 << e
      for (let s = 0; s < 2; s++) {
        const k = 2*e+s
        target[k][i] = i*K
        if (m[e] === caps[e]) continue
        const signed = (mask & bit ? -m[e] : m[e]) + (s ? -1 : 1)
        const next = m.slice()
        next[e] = Math.abs(signed)
        const nextId = locate(next, (mask & ~bit) | (signed < 0 ? bit : 0))
        assert(nextId < N)
        target[k][i] = nextId*K
        const agree = s ? mass-plus[e] : plus[e]
        weight[k][i] = Number(S*(2n*low[e]*mass+2n*(high[e]-low[e])*agree)/(normalizer*mass))
      }
    }
  }
  return { N, K, terminal, weight, target, zPos, zNeg }
}
// Hit probabilities are rounded down and their remainders move to the
// stay outcome. The contraction error bound is (5*horizon+1)/SCALE.
function solve(caps, horizon) {
  const { N,K,terminal,weight,target,zPos,zNeg } = geometry(caps)
  const [t0,t1,t2,t3,t4,t5,t6,t7,t8,t9] = target
  const [p0,p1,p2,p3,p4,p5,p6,p7,p8,p9] = weight
  const useC = caps[4] > 0
  let prev = terminal, next = new Uint32Array(N*K)
  console.log(JSON.stringify({caps, geometryStates:N, states:N*K, horizon}))
  for (let h=1; h<=horizon; h++) {
    for (let i=0, base=0; i<N; i++, base+=K) {
      const j0=t0[i],j1=t1[i],j2=t2[i],j3=t3[i],j4=t4[i],j5=t5[i],
        j6=t6[i],j7=t7[i],j8=t8[i],j9=t9[i]
      const w0=p0[i],w1=p1[i],w2=p2[i],w3=p3[i],w4=p4[i],w5=p5[i],
        w6=p6[i],w7=p7[i],w8=p8[i],w9=p9[i]
      for (let z=0; z<K; z++) {
        const pos=base+z, v=prev[pos]
        let best = Math.max(
          w0*(prev[j0+z]-v)+w1*(prev[j1+z]-v)+w2*(prev[j2+z]-v)+w3*(prev[j3+z]-v),
          w4*(prev[j4+z]-v)+w5*(prev[j5+z]-v),
          w6*(prev[j6+z]-v)+w7*(prev[j7+z]-v), 0)
        if (useC) best = Math.max(best, w8*(prev[j8+z]-v)+w9*(prev[j9+z]-v))
        if (z < K-1) {
          const outward = zPos[z]*(prev[pos+1]-v)
          const inward = zNeg[z]*((z === 0 ? prev[pos+1] : prev[pos-1])-v)
          best = Math.max(best, outward+inward)
        }
        next[pos] = v + Math.floor(best/SCALE)
      }
    }
    ;[prev,next] = [next,prev]
    if (h >= 277 || h === horizon) {
      const error = 5*h+1
      const riskLo = SCALE-prev[0]-error, riskHi = SCALE-prev[0]+error
      console.log(JSON.stringify({h, initial:prev[0], error, riskLo, riskHi,
        denominator:2*SCALE, strictPass:10*riskHi<SCALE,
        strictFail:10*riskLo>SCALE,
        sha256:createHash('sha256').update(String(10*prev[0]-9*SCALE)).digest('hex')}))
    }
  }
}
const args = process.argv.slice(adverseReadout ? 3 : 2).map(Number)
assert(args.length === 5 && args.every(Number.isSafeInteger))
const [shared,companion,c,z,horizon] = args
assert(shared>=1 && companion>=1 && c>=0 && z>=1 && horizon>=1 && horizon<=279)
assert(Math.max(shared,companion,c,z)<=20)
solve([shared,shared,companion,companion,c,z],horizon)
