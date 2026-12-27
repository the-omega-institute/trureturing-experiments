// Count made while the note was revised, section 7.1: records (first label an orbit representative, two later classes, 16 choices
// in K, three different classes) whose 27 formal columns outside T are not 27 different rays, and among them those whose
// columns are independent of each other and of the Haar column after equal rays have been merged.
// Own code, prime 2^31-19, quotient by the 8 columns of T, no projection.  Standard library only, reads and writes no file.
// usage: revision_coincidences NMAX      (NMAX = 13: about four minutes; NMAX = 5: two seconds)
use std::collections::{HashMap, HashSet};
const P: u64 = 2147483629;
type Q = [i64; 4];
type V = [u64; 42];
fn mul(p: &Q, q: &Q) -> Q {
    [p[0]*q[0]-p[1]*q[1]-p[2]*q[2]-p[3]*q[3], p[0]*q[1]+p[1]*q[0]+p[2]*q[3]-p[3]*q[2],
     p[0]*q[2]-p[1]*q[3]+p[2]*q[0]+p[3]*q[1], p[0]*q[3]+p[1]*q[2]-p[2]*q[1]+p[3]*q[0]]
}
fn bar(p: &Q) -> Q { [p[0], -p[1], -p[2], -p[3]] }
fn gcd(a: i64, b: i64) -> i64 { if b == 0 { a.abs() } else { gcd(b, a % b) } }
fn ray(p: &Q) -> Q {
    let mut g = p.iter().fold(0, |g, x| gcd(g, *x));
    if *p.iter().find(|x| **x != 0).unwrap() < 0 { g = -g; }
    [p[0]/g, p[1]/g, p[2]/g, p[3]/g]
}
fn sym(p: &Q) -> Q { let a = ray(p); let b = ray(&bar(p)); if a < b { a } else { b } }
fn powm(mut b: u64, mut e: u64) -> u64 { let mut r = 1; b %= P; while e > 0 { if e & 1 == 1 { r = r*b%P; } b = b*b%P; e >>= 1; } r }
struct Red { mons: Vec<[usize; 4]>, t: Vec<(usize, [u64; 50])>, free: Vec<usize> }
impl Red {
    fn mono(&self, q: &Q) -> [u64; 50] {
        let mut pw = [[1u64; 7]; 4];
        for i in 0..4 { let b = q[i].rem_euclid(P as i64) as u64; for e in 1..7 { pw[i][e] = pw[i][e-1]*b%P; } }
        let mut o = [0; 50];
        for (k, m) in self.mons.iter().enumerate() { o[k] = pw[0][m[0]]*pw[1][m[1]]%P*(pw[2][m[2]]*pw[3][m[3]]%P)%P; }
        o
    }
    fn quot(&self, mut v: [u64; 50]) -> V {              // coordinates in the quotient by the span of the columns of T
        for (c, r) in &self.t { let f = v[*c]; if f != 0 { let g = P-f; for j in 0..50 { v[j] = (v[j]+g*r[j])%P; } } }
        let mut o = [0; 42]; for (i, j) in self.free.iter().enumerate() { o[i] = v[*j]; } o
    }
}
struct Ech { b: Vec<(usize, V)>, full: bool }
impl Ech {
    fn add(&mut self, v: &V) -> bool {                   // true if v is independent of what is there
        let mut v = *v;
        for (c, r) in &self.b { let f = v[*c]; if f != 0 { let g = P-f; for j in 0..42 { v[j] = (v[j]+g*r[j])%P; } } }
        match v.iter().position(|x| *x != 0) {
            None => { self.full = false; false }
            Some(c) => { let i = powm(v[c], P-2); for j in 0..42 { v[j] = v[j]*i%P; } self.b.push((c, v)); true }
        }
    }
    fn cut(&mut self, n: usize) { self.b.truncate(n); }
}
fn main() {
    let nmax: i64 = std::env::args().nth(1).unwrap().parse().unwrap();
    let t0 = std::time::Instant::now();
    let k4: [Q; 4] = [[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]];
    let mut u8s: Vec<Q> = vec![]; for a in [1,-1] { for b in [1,-1] { for c in [1,-1] { u8s.push([1,a,b,c]); } } }
    let mut t12: Vec<Q> = k4.to_vec(); t12.extend(u8s.iter());
    let mut oct: HashSet<Q> = t12.iter().map(ray).collect(); for t in &t12 { oct.insert(ray(&mul(t, &[1,1,0,0]))); } assert_eq!(oct.len(), 24);
    let tset: HashSet<Q> = t12.iter().map(sym).collect(); assert_eq!(tset.len(), 8);
    // quotient by T
    let mut mons = vec![]; for a in [0,2,4,6] { for b in 0..=6-a { for c in 0..=6-a-b { mons.push([a, b, c, 6-a-b-c]); } } } assert_eq!(mons.len(), 50);
    let mut red = Red { mons, t: vec![], free: vec![] };
    let mut tl: Vec<Q> = tset.iter().cloned().collect(); tl.sort();
    for q in &tl {
        let mut v = red.mono(q);
        for (c, r) in &red.t { let f = v[*c]; let g = P-f; if f != 0 { for j in 0..50 { v[j] = (v[j]+g*r[j])%P; } } }
        let c = v.iter().position(|x| *x != 0).unwrap(); let i = powm(v[c], P-2); for j in 0..50 { v[j] = v[j]*i%P; }
        for (_, r) in red.t.iter_mut() { let f = r[c]; if f != 0 { let g = P-f; for j in 0..50 { r[j] = (r[j]+g*v[j])%P; } } }
        red.t.push((c, v));
    }
    red.free = (0..50).filter(|j| red.t.iter().all(|(c, _)| c != j)).collect(); assert_eq!(red.free.len(), 42);
    let df = |n: usize| -> u64 { let mut r = 1u64; let mut n = n as i64-1; while n > 1 { r *= n as u64; n -= 2; } r };
    let mut h = [0u64; 50]; for (k, m) in red.mons.iter().enumerate() { if m.iter().all(|x| x % 2 == 0) { h[k] = m.iter().map(|x| df(*x)).product(); } }
    let haar = red.quot(h);
    // classes and orbits
    let cls = |q: &Q| k4.iter().map(|k| ray(&mul(q, k))).min().unwrap();
    let mut cl: Vec<(i64, Q)> = vec![]; let mut n = 3;
    while n <= nmax {
        let mut s: HashSet<Q> = HashSet::new();
        for tot in [n*n, 4*n*n] { let r = (tot as f64).sqrt() as i64;
            for a in 0..=r { for b in -r..=r { for c in -r..=r { let m = tot-a*a-b*b-c*c; if m < 0 { continue; } let d = (m as f64).sqrt().round() as i64; if d*d != m { continue; }
                for e in [d, -d] { let q = [a, b, c, e]; if ray(&q) == q { s.insert(cls(&q)); } } } } } }
        let mut v: Vec<Q> = s.into_iter().collect(); v.sort(); cl.extend(v.into_iter().map(|q| (n, q))); n += 2;
    }
    let ys: Vec<Q> = cl.iter().map(|x| x.1).collect(); let nc = ys.len(); let idx: HashMap<Q, usize> = ys.iter().enumerate().map(|(i, q)| (*q, i)).collect();
    let mut orb = vec![usize::MAX; nc]; let mut reps = vec![];
    for i in 0..nc { if orb[i] == usize::MAX { for o in &oct { orb[idx[&cls(&mul(&mul(o, &ys[i]), &bar(o)))]] = reps.len(); } reps.push(i); } }
    // label addresses: ids, vectors, owners
    let mut id: HashMap<Q, u32> = HashMap::new(); for q in &tl { let l = id.len() as u32; id.insert(*q, l); }       // ids 0..8 are T
    let mut la = vec![[0u32; 8]; nc]; let mut own: Vec<Vec<u32>> = vec![vec![]; 8]; let mut vec_: Vec<V> = vec![[0; 42]; 8];
    for c in 0..nc { for (j, u) in u8s.iter().enumerate() { let q = sym(&mul(&ys[c], &bar(u))); let l = id.len() as u32; let i = *id.entry(q).or_insert(l);
        if i == l { own.push(vec![]); vec_.push(red.quot(red.mono(&q))); } la[c][j] = i; if !own[i as usize].contains(&(c as u32)) { own[i as usize].push(c as u32); } } }
    let nlab = id.len(); let mut ov = vec![false; nc*nc];
    for l in &own { for a in l { for b in l { ov[*a as usize*nc+*b as usize] = true; } } }
    let selfdup: Vec<bool> = (0..nc).map(|c| la[c].iter().collect::<HashSet<_>>().len() < 8 || la[c].iter().any(|i| *i < 8)).collect();
    // crosses y_a k bar(y_b), all pairs
    let mut x = vec![u32::MAX; nc*nc*4]; let mut xq: Vec<Q> = vec![];
    for a in 0..nc { for b in a+1..nc { for k in 0..4 { let q = sym(&mul(&mul(&ys[a], &k4[k]), &bar(&ys[b]))); let l = id.len() as u32; let i = *id.entry(q).or_insert(l); if i == l { xq.push(q); } x[(a*nc+b)*4+k] = i; x[(b*nc+a)*4+k] = i; } } }
    println!("classes {} orbits {} label rays {} all rays {} classes with a repeated label address {}  {:.0}s", nc, reps.len(), nlab, id.len(), selfdup.iter().filter(|b| **b).count(), t0.elapsed().as_secs_f64());
    let owns = |i: u32, c: usize| -> bool { (i as usize) < nlab && own[i as usize].contains(&(c as u32)) };
    let (mut total, mut coin, mut coin_indep, mut coin_nolaw, mut coin_law) = (0u64, 0u64, 0u64, 0u64, 0u64); let mut by = [0u64; 28];
    for (o, &g) in reps.iter().enumerate() {
        let list: Vec<usize> = (0..nc).filter(|&j| orb[j] >= o && j != g).collect();
        let mut e = Ech { b: vec![], full: true }; let mut sg: HashSet<u32> = HashSet::new(); for i in la[g] { if i >= 8 && sg.insert(i) { e.add(&vec_[i as usize]); } } assert!(e.full); let ng = e.b.len();
        for (ai, &a) in list.iter().enumerate() {
            let mut ready = false; let mut na = 0; let mut fa = true; let mut sa: HashSet<u32> = HashSet::new();
            for &b in &list[ai+1..] {
                total += 16; let lf = ov[g*nc+a] || ov[g*nc+b] || ov[a*nc+b] || selfdup[g] || selfdup[a] || selfdup[b];
                let mut bready = false; let mut nb = 0; let mut fb = true; let mut sb: Vec<u32> = vec![];
                for kh in 0..4 { let x1 = x[(g*nc+a)*4+kh]; for kt in 0..4 { let x2 = x[(g*nc+b)*4+kt]; let x3 = x[(a*nc+b)*4+(kh ^ kt)];
                    let c = lf || x1 < 8 || x2 < 8 || x3 < 8 || x1 == x2 || x1 == x3 || x2 == x3 || [x1, x2, x3].iter().any(|&i| owns(i, g) || owns(i, a) || owns(i, b));
                    if !c { continue; }
                    coin += 1;
                    if !ready { e.cut(ng); e.full = true; sa = sg.clone(); for i in la[a] { if i >= 8 && sa.insert(i) { e.add(&vec_[i as usize]); } } na = e.b.len(); fa = e.full; ready = true; }
                    if !bready { e.cut(na); e.full = true; sb.clear(); for i in la[b] { if i >= 8 && !sa.contains(&i) && !sb.contains(&i) { sb.push(i); e.add(&vec_[i as usize]); } } nb = e.b.len(); fb = e.full; bready = true; }
                    e.cut(nb); e.full = true; let mut done: Vec<u32> = vec![];
                    for i in [x1, x2, x3] { if i < 8 || sa.contains(&i) || sb.contains(&i) || done.contains(&i) { continue; } done.push(i);
                        if (i as usize) < nlab { e.add(&vec_[i as usize]); } else { e.add(&red.quot(red.mono(&xq[i as usize-nlab]))); } }
                    let cols = sa.len()+sb.len()+done.len(); by[cols] += 1; let ind = fa && fb && e.full; let out = e.add(&haar);
                    if !out { coin_law += 1; } else if ind { coin_indep += 1; } else { coin_nolaw += 1; }
                } }
            }
        }
        if o % 6 == 0 || o+1 == reps.len() { println!("orbit {} of {}: records {} with coinciding addresses {} of these independent after merging {} dependent without law {} with law {}  {:.0}s", o+1, reps.len(), total, coin, coin_indep, coin_nolaw, coin_law, t0.elapsed().as_secs_f64()); }
    }
    println!("number of different columns outside T: {:?}", by.iter().enumerate().filter(|(_, c)| **c > 0).collect::<Vec<_>>());
    println!("DONE records {} coinciding {} independent after merging {} dependent without law {} with law {}", total, coin, coin_indep, coin_nolaw, coin_law);
}
