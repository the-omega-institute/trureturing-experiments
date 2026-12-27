// Own census of three labels, two modes, written from the definitions
// (census.rs / congruence.rs of the first author not read before this).
//
//   cens Q  NMAX  threads outdir      rational unit labels, odd part <= NMAX,
//                                     arithmetic modulo 2^31-1, every
//                                     dependent case keeps its circuits
//   cens F  p     threads             all unit-norm rays over F_p
//
// Unknown weights: address rays modulo inversion.  We work modulo the span of
// the 8 columns of T: G is a basis (42 forms) of the symmetric sextic forms
// that vanish on T, a ray q becomes the column G(q), Haar becomes G(192 int).
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

const D: usize = 42;
const M31: u64 = 2147483647;
type Col = [u32; D];
type Q4 = [i64; 4];

fn qmul(a: &Q4, b: &Q4) -> Q4 {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}
fn conj(a: &Q4) -> Q4 {
    [a[0], -a[1], -a[2], -a[3]]
}
fn norm(a: &Q4) -> i64 {
    a.iter().map(|t| t * t).sum()
}
fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}
fn powm(mut b: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    b %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % p;
        }
        b = b * b % p;
        e >>= 1;
    }
    r
}

/// field = 0: rational rays; field = p: rays over F_p
fn ray(q: &Q4, field: i64) -> Q4 {
    if field == 0 {
        let mut g = 0;
        for t in q {
            g = gcd(g, *t);
        }
        let mut s = 1;
        for t in q {
            if *t != 0 {
                if *t < 0 {
                    s = -1;
                }
                break;
            }
        }
        [s * q[0] / g, s * q[1] / g, s * q[2] / g, s * q[3] / g]
    } else {
        let r: Vec<i64> = q.iter().map(|t| t.rem_euclid(field)).collect();
        let f = *r.iter().find(|t| **t != 0).unwrap();
        let inv = powm(f as u64, field as u64 - 2, field as u64) as i64;
        [r[0] * inv % field, r[1] * inv % field, r[2] * inv % field, r[3] * inv % field]
    }
}
fn rayc(q: &Q4, field: i64) -> Q4 {
    let a = ray(q, field);
    let b = ray(&conj(q), field);
    if a < b { a } else { b }
}

const K4: [Q4; 4] = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
fn u8s() -> Vec<Q4> {
    let mut v = vec![];
    for a in [1, -1] {
        for b in [1, -1] {
            for c in [1, -1] {
                v.push([1, a, b, c]);
            }
        }
    }
    v
}
fn group_o() -> Vec<Q4> {
    let mut v: Vec<Q4> = vec![[1, 0, 0, 0]];
    let gens = [[1, 1, 0, 0], [1, 0, 1, 0]];
    let mut i = 0;
    while i < v.len() {
        for g in &gens {
            let r = ray(&qmul(&v[i], g), 0);
            if !v.contains(&r) {
                v.push(r);
            }
        }
        i += 1;
    }
    assert!(v.len() == 24);
    v
}

fn monos() -> Vec<[usize; 4]> {
    let mut v = vec![];
    for a in (0..7).step_by(2) {
        for b in 0..7 - a {
            for c in 0..7 - a - b {
                v.push([a, b, c, 6 - a - b - c]);
            }
        }
    }
    assert!(v.len() == 50);
    v
}
fn dfact(n: i64) -> i64 {
    if n <= 1 { 1 } else { n * dfact(n - 2) }
}

struct Ctx<const P: u64> {
    mon: Vec<[usize; 4]>,
    g: Vec<Vec<u64>>, // 42 x 50, null space basis: one free monomial + 8 pivots
    free: [usize; D],
    pivs: [usize; 8],
    co: [[u64; D]; 8],
    haar: Col,
    field: i64,
}

fn ev<const P: u64>(mon: &[[usize; 4]], q: &Q4) -> Vec<u64> {
    let r: Vec<u64> = q.iter().map(|t| t.rem_euclid(P as i64) as u64).collect();
    let mut pw = [[1u64; 7]; 4];
    for i in 0..4 {
        for k in 1..7 {
            pw[i][k] = pw[i][k - 1] * r[i] % P;
        }
    }
    mon.iter()
        .map(|m| pw[0][m[0]] * pw[1][m[1]] % P * pw[2][m[2]] % P * pw[3][m[3]] % P)
        .collect()
}

/// null space {f : row.f = 0}, rows over F_P with n columns
fn nullspace<const P: u64>(rows: &[Vec<u64>], n: usize) -> Vec<Vec<u64>> {
    let mut m: Vec<Vec<u64>> = rows.to_vec();
    let mut piv = vec![];
    let mut r = 0;
    for c in 0..n {
        let mut s = r;
        while s < m.len() && m[s][c] == 0 {
            s += 1;
        }
        if s == m.len() {
            continue;
        }
        m.swap(r, s);
        let inv = powm(m[r][c], P - 2, P);
        for t in m[r].iter_mut() {
            *t = *t * inv % P;
        }
        for i in 0..m.len() {
            if i != r && m[i][c] != 0 {
                let f = m[i][c];
                for j in 0..n {
                    m[i][j] = (m[i][j] + (P - f) * m[r][j]) % P;
                }
            }
        }
        piv.push(c);
        r += 1;
        if r == m.len() {
            break;
        }
    }
    let mut out = vec![];
    for f in 0..n {
        if piv.contains(&f) {
            continue;
        }
        let mut v = vec![0u64; n];
        v[f] = 1;
        for (i, p) in piv.iter().enumerate() {
            v[*p] = (P - m[i][f]) % P;
        }
        out.push(v);
    }
    out
}

impl<const P: u64> Ctx<P> {
    fn new(field: i64) -> Self {
        let mon = monos();
        let mut t: Vec<Q4> = K4.to_vec();
        t.extend(u8s());
        let rows: Vec<Vec<u64>> = t.iter().map(|q| ev::<P>(&mon, q)).collect();
        let g = nullspace::<P>(&rows, 50);
        assert!(g.len() == D, "rank of T columns is not 8 mod p");
        let h: Vec<u64> = mon
            .iter()
            .map(|m| {
                if m.iter().any(|t| t % 2 == 1) {
                    0
                } else {
                    (m.iter().map(|t| dfact(*t as i64 - 1)).product::<i64>() as u64) % P
                }
            })
            .collect();
        let mut used = vec![0usize; 50];
        for f in &g {
            for j in 0..50 {
                if f[j] != 0 {
                    used[j] += 1;
                }
            }
        }
        // the free monomial of row i is the last nonzero entry equal to 1
        // that no other row uses
        let mut free = [0usize; D];
        for i in 0..D {
            free[i] = (0..50).find(|j| g[i][*j] == 1 && used[*j] == 1
                && (0..D).all(|l| l == i || g[l][*j] == 0)).unwrap();
        }
        let ps: Vec<usize> = (0..50).filter(|j| !free.contains(j)).collect();
        // a pivot monomial used by one row only could be mistaken for a free
        // one; both choices describe the same row, but we need 8 others
        assert!(ps.len() == 8);
        let mut pivs = [0usize; 8];
        let mut co = [[0u64; D]; 8];
        for k in 0..8 {
            pivs[k] = ps[k];
            for i in 0..D {
                co[k][i] = g[i][ps[k]];
            }
        }
        let mut c = Ctx { mon, g, free, pivs, co, haar: [0; D], field };
        c.haar = c.apply(&h);
        // consistency with the dense product
        for i in 0..D {
            let mut t = 0u64;
            for j in 0..50 {
                t = (t + c.g[i][j] * h[j]) % P;
            }
            assert!(t as u32 == c.haar[i]);
        }
        c
    }
    fn apply(&self, v: &[u64]) -> Col {
        let mut acc = [0u64; D];
        for i in 0..D {
            acc[i] = v[self.free[i]];
        }
        for k in 0..8 {
            let x = v[self.pivs[k]];
            let c = &self.co[k];
            for i in 0..D {
                acc[i] += c[i] * x;
            }
            if P == M31 && k % 3 == 2 {
                for i in 0..D {
                    acc[i] = part::<P>(acc[i]);
                }
            }
        }
        let mut o = [0u32; D];
        for i in 0..D {
            o[i] = full::<P>(acc[i]);
        }
        o
    }
    fn col(&self, q: &Q4) -> Col {
        self.apply(&ev::<P>(&self.mon, q))
    }
}

#[inline(always)]
fn part<const P: u64>(x: u64) -> u64 {
    if P == M31 { (x & M31) + (x >> 31) } else { x }
}
#[inline(always)]
fn full<const P: u64>(x: u64) -> u32 {
    if P == M31 {
        let y = (x & M31) + (x >> 31);
        let z = (y & M31) + (y >> 31);
        let w = (z & M31) + (z >> 31);
        (if w >= M31 { w - M31 } else { w }) as u32
    } else {
        (x % P) as u32
    }
}

#[derive(Clone)]
struct Basis<const P: u64> {
    k: usize,
    rows: [Col; 28],
    piv: [usize; 28],
}
impl<const P: u64> Basis<P> {
    fn new() -> Self {
        Basis { k: 0, rows: [[0; D]; 28], piv: [0; 28] }
    }
    #[inline]
    fn reduce(&self, v: &Col) -> Col {
        let mut acc = [0u64; D];
        for j in 0..D {
            acc[j] = v[j] as u64;
        }
        let mut cnt = 0;
        for i in 0..self.k {
            let c = v[self.piv[i]] as u64;
            if c == 0 {
                continue;
            }
            let nc = P - c;
            let r = &self.rows[i];
            for j in 0..D {
                acc[j] += nc * r[j] as u64;
            }
            cnt += 1;
            if P == M31 && cnt == 3 {
                for j in 0..D {
                    acc[j] = part::<P>(acc[j]);
                }
                cnt = 0;
            }
        }
        let mut o = [0u32; D];
        for j in 0..D {
            o[j] = full::<P>(acc[j]);
        }
        o
    }
    /// adds v; true if it was independent
    fn add(&mut self, v: &Col) -> bool {
        let mut r = self.reduce(v);
        let j = match r.iter().position(|t| *t != 0) {
            None => return false,
            Some(j) => j,
        };
        let inv = powm(r[j] as u64, P - 2, P);
        for t in r.iter_mut() {
            *t = full::<P>(*t as u64 * inv);
        }
        for i in 0..self.k {
            let c = self.rows[i][j] as u64;
            if c != 0 {
                let nc = P - c;
                let row = &mut self.rows[i];
                for l in 0..D {
                    row[l] = full::<P>(row[l] as u64 + nc * r[l] as u64);
                }
            }
        }
        self.rows[self.k] = r;
        self.piv[self.k] = j;
        self.k += 1;
        true
    }
}
/// fraction free elimination step: v <- a[j] v - v[j] a, j = leading index of a
#[inline]
fn elim<const P: u64>(v: &Col, a: &Col, j: usize) -> Col {
    let x = a[j] as u64;
    let y = v[j] as u64;
    if y == 0 {
        return *v;
    }
    let ny = P - y;
    let mut o = [0u32; D];
    for l in 0..D {
        o[l] = full::<P>(x * v[l] as u64 + ny * a[l] as u64);
    }
    o
}
#[inline]
fn lead(v: &Col) -> Option<usize> {
    v.iter().position(|t| *t != 0)
}

// ---------------------------------------------------------------- labels
struct Labels {
    rep: Vec<Q4>,            // one representative per class yK
    index: HashMap<Q4, usize>, // every ray -> class
    orbit: Vec<usize>,
    orb_rep: Vec<usize>,
    orb_size: Vec<usize>,
    tag: Vec<i64>,           // n (Q mode)
}
fn make_labels(rays: Vec<(Q4, i64)>, field: i64) -> Labels {
    let mut index = HashMap::new();
    let mut rep = vec![];
    let mut tag = vec![];
    for (q, n) in &rays {
        if index.contains_key(q) {
            continue;
        }
        let id = rep.len();
        let mut kk = HashSet::new();
        for k in &K4 {
            let r = ray(&qmul(q, k), field);
            index.insert(r, id);
            kk.insert(r);
        }
        assert!(kk.len() == 4);
        rep.push(*q);
        tag.push(*n);
    }
    assert!(index.len() == rays.len(), "rays not closed under right mult. by K");
    let o = group_o();
    let nc = rep.len();
    let mut orbit = vec![usize::MAX; nc];
    let mut orb_rep = vec![];
    let mut orb_size = vec![];
    for c in 0..nc {
        if orbit[c] != usize::MAX {
            continue;
        }
        let id = orb_rep.len();
        orb_rep.push(c);
        let mut sz = 0;
        for g in &o {
            let r = ray(&qmul(&qmul(g, &rep[c]), &conj(g)), field);
            let d = index[&r];
            if orbit[d] == usize::MAX {
                orbit[d] = id;
                sz += 1;
            } else {
                assert!(orbit[d] == id);
            }
        }
        orb_size.push(sz);
    }
    Labels { rep, index, orbit, orb_rep, orb_size, tag }
}

/// all circuits (relation supports) among the distinct non-T address rays of a
/// label list, and whether Haar lies in the span.  Returns
/// (number of distinct rays, rank, haar_in_span, supports)
fn analyse<const P: u64>(
    ctx: &Ctx<P>,
    labels: &[Q4],
    tset: &HashSet<Q4>,
    want: bool,
) -> (usize, usize, bool, Vec<Vec<Q4>>) {
    let us = u8s();
    let mut rays: Vec<Q4> = vec![];
    let mut push = |q: Q4| {
        let r = rayc(&q, ctx.field);
        if !tset.contains(&r) && !rays.contains(&r) {
            rays.push(r);
        }
    };
    for y in labels {
        for u in &us {
            push(qmul(y, &conj(u)));
        }
    }
    for a in 0..labels.len() {
        for b in a + 1..labels.len() {
            push(qmul(&labels[a], &conj(&labels[b])));
        }
    }
    let n = rays.len();
    // column relations: rref of the 42 x (n+1) matrix
    let cols: Vec<Col> = rays.iter().map(|q| ctx.col(q)).collect();
    relations::<P>(ctx, &rays, &cols, want)
}

fn relations<const P: u64>(
    ctx: &Ctx<P>,
    rays: &[Q4],
    cols: &[Col],
    want: bool,
) -> (usize, usize, bool, Vec<Vec<Q4>>) {
    let n = rays.len();
    let mut m: Vec<Vec<u64>> = (0..D)
        .map(|i| {
            let mut r: Vec<u64> = cols.iter().map(|c| c[i] as u64).collect();
            r.push(ctx.haar[i] as u64);
            r
        })
        .collect();
    let mut piv = vec![];
    let mut r = 0;
    for c in 0..=n {
        let mut s = r;
        while s < D && m[s][c] == 0 {
            s += 1;
        }
        if s == D {
            continue;
        }
        m.swap(r, s);
        let inv = powm(m[r][c], P - 2, P);
        for t in m[r].iter_mut() {
            *t = *t * inv % P;
        }
        let pr = m[r].clone();
        for i in 0..D {
            if i != r && m[i][c] != 0 {
                let f = P - m[i][c];
                for j in c..=n {
                    m[i][j] = full::<P>(m[i][j] + f * pr[j]) as u64;
                }
            }
        }
        piv.push(c);
        r += 1;
    }
    let haar_in = !piv.contains(&n);
    let rank = piv.iter().filter(|c| **c < n).count();
    let mut sup = vec![];
    if want {
        for f in 0..n {
            if piv.contains(&f) {
                continue;
            }
            let mut s = vec![rays[f]];
            for (i, p) in piv.iter().enumerate() {
                if *p < n && m[i][f] != 0 {
                    s.push(rays[*p]);
                }
            }
            s.sort();
            sup.push(s);
        }
    }
    (n, rank, haar_in, sup)
}

#[derive(Default, Clone)]
struct Tally {
    // index 1..3: number of labels in the lowest orbit; weights 1/that
    all: [u128; 4],
    indep: [u128; 4],
    law: [u128; 4],
    dep_nolaw: u64,
    dep_nolaw_rep: u64,
    dedup_ok: u64,
    dedup_ok_rep: u64,
    law_rep: u64,
    t_slow: f64,
    laws: Vec<(Vec<Q4>, usize)>,
    sup: HashSet<Vec<Q4>>,
    special: u64,
    special_law: u64,
}

fn work<const P: u64>(
    ctx: &Ctx<P>,
    lab: &Labels,
    o: usize,
    c1: usize,
    cols: &[Vec<Col>],
    lrays: &[Vec<Q4>],
    tset: &HashSet<Q4>,
    tl: &mut Tally,
    qmode: bool,
) {
    let nc = lab.rep.len();
    let c0 = lab.orb_rep[o];
    let y0 = lab.rep[c0];
    let y1 = lab.rep[c1];
    let mut b01 = Basis::<P>::new();
    for c in &cols[c0] {
        b01.add(c);
    }
    for c in &cols[c1] {
        b01.add(c);
    }
    let x01: Vec<Col> = K4.iter().map(|k| ctx.col(&qmul(&qmul(&y0, k), &conj(&y1)))).collect();
    let w = lab.orb_size[o] as u128;
    for c2 in c1..nc {
        if lab.orbit[c2] < o {
            continue;
        }
        let low = 1 + (lab.orbit[c1] == o) as usize + (lab.orbit[c2] == o) as usize;
        // ordered triples represented: 6, 3 (c1==c2) ... handled below
        let mult: u128 = if c1 == c2 { 1 } else { 2 };
        let y2 = lab.rep[c2];
        let mut b = b01.clone();
        for c in &cols[c2] {
            b.add(c);
        }
        let k0 = b.k;
        let h = b.reduce(&ctx.haar);
        let r01: Vec<Col> = x01.iter().map(|c| b.reduce(c)).collect();
        // labels y0, y1 k1, y2 k2 : crossings y0 k1^-1 y1^-1, y0 k2^-1 y2^-1,
        // y1 k1 k2^-1 y2^-1;  K is commutative on rays, k^-1 = k
        let mut x02 = [[0u32; D]; 4];
        let mut x12 = [[0u32; D]; 4];
        let mut r02 = [[0u32; D]; 4];
        let mut r12 = [[0u32; D]; 4];
        for k in 0..4 {
            x02[k] = ctx.col(&qmul(&qmul(&y0, &K4[k]), &conj(&y2)));
            x12[k] = ctx.col(&qmul(&qmul(&y1, &K4[k]), &conj(&y2)));
            r02[k] = b.reduce(&x02[k]);
            r12[k] = b.reduce(&x12[k]);
        }
        for k1 in 0..4 {
            let a = &r01[k1];
            let la = lead(a);
            let ha = match la {
                None => h,
                Some(j) => elim::<P>(&h, a, j),
            };
            for k2 in 0..4 {
                // product of units k1,k2 as index (Klein four group = xor)
                let k12 = k1 ^ k2;
                let mut rk = k0 + la.is_some() as usize;
                let mut v = r02[k2];
                let mut c = r12[k12];
                let mut hh = ha;
                if let Some(j) = la {
                    v = elim::<P>(&v, a, j);
                    c = elim::<P>(&c, a, j);
                }
                if let Some(j) = lead(&v) {
                    c = elim::<P>(&c, &v, j);
                    hh = elim::<P>(&hh, &v, j);
                    rk += 1;
                }
                if let Some(j) = lead(&c) {
                    hh = elim::<P>(&hh, &c, j);
                    rk += 1;
                }
                let law = lead(&hh).is_none();
                tl.all[low] += w * mult;
                if rk == 27 && !law {
                    tl.indep[low] += w * mult;
                    continue;
                }
                if law {
                    tl.law[low] += w * mult;
                }
                if qmode {
                    let ts = std::time::Instant::now();
                    let ls = [y0, ray(&qmul(&y1, &K4[k1]), ctx.field), ray(&qmul(&y2, &K4[k2]), ctx.field)];
                    let mut rays: Vec<Q4> = Vec::with_capacity(27);
                    let mut cs: Vec<Col> = Vec::with_capacity(27);
                    let mut psh = |r: Q4, c: &Col| {
                        if !tset.contains(&r) && !rays.contains(&r) {
                            rays.push(r);
                            cs.push(*c);
                        }
                    };
                    for c in [c0, c1, c2] {
                        for i in 0..8 {
                            psh(lrays[c][i], &cols[c][i]);
                        }
                    }
                    let q01 = qmul(&qmul(&y0, &K4[k1]), &conj(&y1));
                    let q02 = qmul(&qmul(&y0, &K4[k2]), &conj(&y2));
                    let q12 = qmul(&qmul(&y1, &K4[k12]), &conj(&y2));
                    psh(rayc(&q01, ctx.field), &x01[k1]);
                    psh(rayc(&q02, ctx.field), &x02[k2]);
                    psh(rayc(&q12, ctx.field), &x12[k12]);
                    let (nn, rr, hin, sup) = relations::<P>(ctx, &rays, &cs, true);
                    assert!(hin == law);
                    let repeated = c1 == c0 || c2 == c0 || c1 == c2;
                    if hin {
                        tl.laws.push((ls.to_vec(), low));
                        tl.law_rep += repeated as u64;
                    } else if nn == rr {
                        // only repeated rays: independent once they are merged
                        if repeated { tl.dedup_ok_rep += 1; } else { tl.dedup_ok += 1; }
                    } else if repeated {
                        tl.dep_nolaw_rep += 1;
                    } else {
                        tl.dep_nolaw += 1;
                    }
                    for s in sup {
                        tl.sup.insert(s);
                    }
                    tl.t_slow += ts.elapsed().as_secs_f64();
                }
            }
        }
    }
}

fn run<const P: u64>(qmode: bool, nmax: i64, threads: usize, outdir: &str) {
    let field: i64 = if qmode { 0 } else { P as i64 };
    let ctx = Arc::new(Ctx::<P>::new(field));
    // labels
    let mut rays: Vec<(Q4, i64)> = vec![];
    if qmode {
        let mut n = 3;
        while n <= nmax {
            let mut seen = HashSet::new();
            for big in [n * n, 4 * n * n] {
                let m = (big as f64).sqrt() as i64 + 1;
                for a in -m..=m {
                    for b in -m..=m {
                        for c in -m..=m {
                            let r = big - a * a - b * b - c * c;
                            if r < 0 {
                                continue;
                            }
                            let d = (r as f64).sqrt().round() as i64;
                            if d * d != r {
                                continue;
                            }
                            for d in [d, -d] {
                                let q = [a, b, c, d];
                                if gcd(gcd(a, b), gcd(c, d)) != 1 {
                                    continue;
                                }
                                if ray(&q, 0) == q && seen.insert(q) {
                                    rays.push((q, n));
                                }
                            }
                        }
                    }
                }
            }
            println!("n={} rays {} classes {}", n, seen.len(), seen.len() / 4);
            n += 2;
        }
    } else {
        let p = field;
        let squares: HashSet<i64> = (1..p).map(|t| t * t % p).collect();
        let mut seen = HashSet::new();
        for a in 0..p {
            for b in 0..p {
                for c in 0..p {
                    for d in 0..p {
                        let q = [a, b, c, d];
                        if q == [0, 0, 0, 0] || ray(&q, p) != q {
                            continue;
                        }
                        if squares.contains(&(norm(&q) % p)) && seen.insert(q) {
                            rays.push((q, 0));
                        }
                    }
                }
            }
        }
        println!("p={} unit rays {} classes {}", p, seen.len(), seen.len() / 4);
    }
    if qmode {
        let mut v: Vec<(i64, Q4, Q4)> = rays
            .iter()
            .map(|(q, n)| (*n, K4.iter().map(|k| ray(&qmul(q, k), 0)).min().unwrap(), *q))
            .collect();
        v.sort();
        rays = v.iter().map(|(n, _, q)| (*q, *n)).collect();
    }
    let lab = Arc::new(make_labels(rays, field));
    let nc = lab.rep.len();
    println!("classes {} orbits {}", nc, lab.orb_rep.len());
    let us = u8s();
    let cols: Arc<Vec<Vec<Col>>> = Arc::new(
        lab.rep
            .iter()
            .map(|y| us.iter().map(|u| ctx.col(&qmul(y, &conj(u)))).collect())
            .collect(),
    );
    let lrays: Arc<Vec<Vec<Q4>>> = Arc::new(
        lab.rep
            .iter()
            .map(|y| us.iter().map(|u| rayc(&qmul(y, &conj(u)), field)).collect())
            .collect(),
    );
    let mut tset = HashSet::new();
    for t in K4.iter().chain(us.iter()) {
        tset.insert(rayc(t, field));
    }
    assert!(tset.len() == 8);
    let tset = Arc::new(tset);
    // jobs (orbit, c1)
    let mut jobs = vec![];
    for o in 0..lab.orb_rep.len() {
        for c1 in 0..nc {
            if lab.orbit[c1] >= o {
                jobs.push((o, c1));
            }
        }
    }
    let jobs = Arc::new(jobs);
    let next = Arc::new(AtomicUsize::new(0));
    let total = Arc::new(Mutex::new(Tally::default()));
    let t0 = std::time::Instant::now();
    let mut hs = vec![];
    for _ in 0..threads {
        let (ctx, lab, cols, lrays, tset, jobs, next, total) = (
            ctx.clone(), lab.clone(), cols.clone(), lrays.clone(), tset.clone(),
            jobs.clone(), next.clone(), total.clone(),
        );
        hs.push(std::thread::spawn(move || {
            let mut tl = Tally::default();
            loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= jobs.len() {
                    break;
                }
                if i % 1000 == 0 {
                    eprintln!("job {}/{} {:.0}s", i, jobs.len(), t0.elapsed().as_secs_f64());
                }
                let (o, c1) = jobs[i];
                work::<P>(&ctx, &lab, o, c1, &cols, &lrays, &tset, &mut tl, qmode);
            }
            // merge
            let mut g = total.lock().unwrap();
            for i in 0..4 {
                g.all[i] += tl.all[i];
                g.indep[i] += tl.indep[i];
                g.law[i] += tl.law[i];
            }
            g.dep_nolaw += tl.dep_nolaw;
            g.dep_nolaw_rep += tl.dep_nolaw_rep;
            g.dedup_ok += tl.dedup_ok;
            g.dedup_ok_rep += tl.dedup_ok_rep;
            g.law_rep += tl.law_rep;
            g.t_slow += tl.t_slow;
            g.laws.extend(tl.laws);
            g.sup.extend(tl.sup);
        }));
    }
    for h in hs {
        h.join().unwrap();
    }
    let mut tl = total.lock().unwrap();
    // ordered counts.  An unordered triple {c0,c1,c2} (as a multiset with K
    // choices) is met once for every member of the lowest orbit that is
    // conjugated to the representative; an ordered triple with first label
    // the representative stands for orb_size ordered triples, and the first
    // label of an arbitrary ordered triple need not be in the lowest orbit.
    let ordered = |v: &[u128; 4]| -> f64 {
        // v[l]: sum of orb_size * (#ordered (c1,c2)) with l labels in the
        // lowest orbit; ordered triples = 3/l * v[l]
        (1..4).map(|l| v[l] as f64 * 3.0 / l as f64).sum()
    };
    println!(
        "ordered triples x16: all {} independent {} with law {}",
        ordered(&tl.all), ordered(&tl.indep), ordered(&tl.law)
    );
    println!("expected all: {}", (nc as u128).pow(3) * 16);
    println!("time {:.0}s", t0.elapsed().as_secs_f64());
    if !qmode {
        return;
    }
    println!(
        "representative records, distinct classes: independent only after merging equal rays {}, \
         dependent without law {}, with law {}; \
         repeated classes: {} / dependent without law {}, with law {}; circuits {}; slow path {:.0}s",
        tl.dedup_ok, tl.dep_nolaw, tl.laws.len() as u64 - tl.law_rep, tl.dedup_ok_rep, tl.dep_nolaw_rep, tl.law_rep,
        tl.sup.len(), tl.t_slow
    );
    // third label in K, and two labels in K
    let (mut sp, mut sl) = (0u64, 0u64);
    let mut dep = 0u64;
    let mut extra = vec![];
    let mut sup2 = vec![];
    for o in 0..lab.orb_rep.len() {
        let y0 = lab.rep[lab.orb_rep[o]];
        for c1 in 0..nc {
            if lab.orbit[c1] < o {
                continue;
            }
            for k1 in &K4 {
                let y1 = ray(&qmul(&lab.rep[c1], k1), 0);
                for k2 in &K4 {
                    let ls = [y0, y1, *k2];
                    let (n, r, hin, s) = analyse::<P>(&ctx, &ls, &tset, true);
                    sp += 1;
                    if n != r {
                        dep += 1;
                    }
                    if hin {
                        sl += 1;
                        extra.push(ls.to_vec());
                    }
                    sup2.extend(s);
                }
            }
        }
        // one label with all of K
        let ls = [y0, K4[0], K4[1], K4[2], K4[3]];
        let (_n, _r, hin, s) = analyse::<P>(&ctx, &ls, &tset, true);
        sup2.extend(s);
        sp += 1;
        if hin {
            sl += 1;
            extra.push(ls.to_vec());
        }
    }
    println!("third label in K (and one label with all of K): {} cases, {} dependent, {} with law", sp, dep, sl);
    tl.sup.extend(sup2);
    let mut f = std::fs::File::create(format!("{}/laws_{}.txt", outdir, nmax)).unwrap();
    for (l, low) in &tl.laws {
        writeln!(f, "{:?} {}", l, low).unwrap();
    }
    for l in &extra {
        writeln!(f, "K {:?}", l).unwrap();
    }
    let mut f = std::fs::File::create(format!("{}/circuits_{}.txt", outdir, nmax)).unwrap();
    for s in &tl.sup {
        writeln!(f, "{:?}", s).unwrap();
    }
    println!("circuits in total {}", tl.sup.len());
    let mut f = std::fs::File::create(format!("{}/classes_{}.txt", outdir, nmax)).unwrap();
    for c in 0..nc {
        writeln!(f, "{} {:?} orbit {}", lab.tag[c], lab.rep[c], lab.orbit[c]).unwrap();
    }
    let _ = &lab.index;
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let v: i64 = a[2].parse().unwrap();
    let th: usize = a[3].parse().unwrap();
    if a[1] == "Q" {
        run::<M31>(true, v, th, &a[4]);
    } else {
        match v {
            7 => run::<7>(false, 0, th, ""),
            11 => run::<11>(false, 0, th, ""),
            13 => run::<13>(false, 0, th, ""),
            17 => run::<17>(false, 0, th, ""),
            19 => run::<19>(false, 0, th, ""),
            23 => run::<23>(false, 0, th, ""),
            29 => run::<29>(false, 0, th, ""),
            _ => panic!("p"),
        }
    }
}
