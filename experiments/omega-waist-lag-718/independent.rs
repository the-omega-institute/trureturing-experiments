// Independent certificate for the 21 given blocks. No checker source is imported.
// TARGET_DIR=... rustc --edition=2021 -C opt-level=3 -C debug-assertions=yes -C overflow-checks=yes independent.rs
// Use a one-copy charge at lag 20 and a single global extra unit.
// Compile with --cfg omit_slack to remove all run-endpoint deductions.
// Distances in short, fully known hulls are ordinary linear distances.
type I = i32;
type Scores = [I; 4];
fn sum(a: &[I]) -> I {
    a.iter().sum()
}
fn rev(a: &[I]) -> Vec<I> {
    a.iter().copied().rev().collect()
}
fn lag(w: &[I], d: usize) -> I {
    w.iter().zip(w.iter().skip(d)).map(|(x, y)| x * y).sum()
}
fn near(a: &[I]) -> I {
    lag(a, 0) + 2 * (1..=10).map(|d| lag(a, d)).sum::<I>()
}
fn rate(d: usize, c: I) -> I {
    match d {
        11..=19 => (c - 1).min(2 * (21 - d) as I),
        20 => 1,
        _ => 0,
    }
}
fn charge(a: &[I], c: I) -> I {
    (11..=20).map(|d| (4 - lag(a, d)) * rate(d, c)).sum::<I>() + 1
}
fn add(a: Scores, b: Scores) -> Scores {
    std::array::from_fn(|i| a[i] + b[i])
}
fn bound(k: I, budget: I, cap: I, error: I, ends: Scores) -> I {
    (1..=4)
        .map(|s| {
            (s * (k + budget * cap) + s * (s - 1) / 2 * budget + error + ends[(s - 1) as usize])
                .div_euclid(s)
        })
        .min()
        .unwrap()
}
fn contribution(d: usize, x: I, y: I) -> I {
    if d <= 10 {
        (x + y - 2).max(0)
    } else {
        x * y
    }
}
fn limit(d: usize) -> I {
    if d <= 10 {
        2 + 4 * (7 - d as I).max(0)
    } else {
        4
    }
}
fn support(a: &[I]) -> Vec<(usize, I)> {
    a.iter()
        .enumerate()
        .filter_map(|(i, &v)| (v > 0).then_some((i, v)))
        .collect()
}
fn usage(a: &[(usize, I)]) -> [I; 105] {
    let mut f = [0; 105];
    for (j, &(y, v)) in a.iter().enumerate() {
        for &(x, w) in &a[..j] {
            f[y - x] += contribution(y - x, v, w)
        }
    }
    f
}
fn together(a: &[(usize, I)], b: &[(usize, I)]) -> Option<[I; 125]> {
    let mut u = [0; 125];
    for &(i, v) in a {
        for &(j, w) in b {
            u[51 + i - j] += v * w;
            if u[51 + i - j] > 4 {
                return None;
            }
        }
    }
    Some(u)
}
struct Side {
    l: usize,
    fixed: usize,
    c: I,
    other: Vec<(usize, I)>,
    points: Vec<(usize, I)>,
    used: [I; 105],
    cross: [I; 125],
    best: Scores,
}
impl Side {
    fn visit(&mut self, start: usize) {
        let n = self.l;
        let inserted = &self.points[self.fixed..];
        if !inserted.is_empty() {
            let mut prefix = [0; 21];
            for &(i, v) in inserted {
                prefix[i + 1 - n] = v;
            }
            for j in 1..=20 {
                prefix[j] += prefix[j - 1]
            }
            let mut gain = 0;
            let mut correction = 0;
            let exact = prefix[10];
            for (t, &(i, v)) in inserted.iter().enumerate() {
                let p = i - n;
                let local = if p < 10 {
                    prefix[p + 11]
                } else {
                    (p - 10..10)
                        .map(|x| prefix[x + 11] - prefix[x])
                        .fold(self.c, I::max)
                };
                gain += v * (local - self.c);
                for &(j, w) in &self.points[..self.fixed + t] {
                    let d = i - j;
                    if d <= 10 {
                        if j < n {
                            gain += 2 * v * w;
                        }
                    } else if d <= 20 {
                        let centers = if j < n {
                            0
                        } else {
                            prefix[j - n + 11] - prefix[10]
                        };
                        correction += v * w * (centers - rate(d, self.c));
                    }
                }
            }
            for s in 1..=4 {
                let val = s * gain + correction - s * (s - 1) / 2 * exact;
                let best = &mut self.best[(s - 1) as usize];
                *best = (*best).max(val);
            }
        }
        // A nonzero first site after the exact strip cannot improve the
        // all-zero end: all early windows are contained in far start 10.
        let stop = if inserted.is_empty() { n + 10 } else { n + 20 };
        for i in start..stop {
            let run: I = self
                .points
                .iter()
                .rev()
                .take_while(|&&(j, _)| i - j <= 10)
                .map(|&(_, w)| w)
                .sum();
            for v in 1..=2 {
                if run + v > 7
                    || self
                        .points
                        .iter()
                        .any(|&(j, w)| self.used[i - j] + contribution(i - j, v, w) > limit(i - j))
                    || self
                        .other
                        .iter()
                        .any(|&(j, w)| self.cross[51 + i - j] + v * w > 4)
                {
                    break;
                }
                for &(j, w) in &self.points {
                    self.used[i - j] += contribution(i - j, v, w)
                }
                for &(j, w) in &self.other {
                    self.cross[51 + i - j] += v * w
                }
                self.points.push((i, v));
                self.visit(i + 1);
                self.points.pop();
                for &(j, w) in &self.points {
                    self.used[i - j] -= contribution(i - j, v, w)
                }
                for &(j, w) in &self.other {
                    self.cross[51 + i - j] -= v * w
                }
            }
        }
    }
}
fn side(a: &[I], b: &[I], c: I) -> Scores {
    let points = support(a);
    let other = support(b);
    let mut st = Side {
        l: a.len(),
        fixed: points.len(),
        c,
        used: usage(&points),
        cross: together(&points, &other).unwrap(),
        other,
        points,
        best: [0; 4],
    };
    st.visit(a.len());
    st.best
}

// Recompute all one-site capacities at each node. Select the most rewarding
// site first, with no dependence on a prefix order or five-site increments.
fn short(a: &mut [I], free: &mut [bool], c: I, ends: Scores, nodes: &mut u64) -> I {
    *nodes += 1;
    let p = support(a);
    let u = usage(&p);
    if (1..a.len()).any(|d| u[d] > limit(d)) {
        return 0;
    }
    let stop = a.len() - 11;
    let cap = |s: usize| if s >= 61 && s + 21 <= stop { c } else { 7 };
    let mut remaining = [0; 101];
    for j in 41..=stop {
        remaining[j] = cap(j) - sum(&a[j..j + 11]);
        if remaining[j] < 0 {
            return 0;
        }
    }
    let mut mx = [0; 101];
    for i in 51..stop {
        if !free[i] {
            continue;
        }
        let mut z = 2.min(*remaining[i - 10..=i].iter().min().unwrap());
        for &(j, _) in &p {
            let d = i.abs_diff(j);
            let x = if i >= d { a[i - d] } else { 0 };
            let y = *a.get(i + d).unwrap_or(&0);
            while z > 0 && u[d] + contribution(d, x, z) + contribution(d, y, z) > limit(d) {
                z -= 1
            }
            if z == 0 {
                break;
            }
        }
        mx[i] = z;
    }
    let mut extras = ends;
    let mut best = None;
    for i in 51..stop {
        if mx[i] == 0 {
            continue;
        }
        let r = i - 10..=i + 10;
        let mix = sum(&a[r.clone()]);
        let own = sum(&mx[r]).min(remaining[i - 10] + remaining[i] - 1);
        let tax: I = p.iter().map(|&(j, v)| v * rate(i.abs_diff(j), c)).sum();
        let gain = own + 2 * mix - c;
        for s in 1..=4 {
            extras[(s - 1) as usize] += mx[i] * (s * gain - s * (s - 1) / 2 - tax).max(0);
        }
        best = best.max(Some((3 * gain - tax, i)));
    }
    let upper = bound(near(a), 58 - sum(a), c, charge(a, c), extras);
    if upper < 532 {
        return upper;
    }
    let Some((_, i)) = best else { return upper };
    let mut answer = 0;
    free[i] = false;
    for v in 0..=mx[i] {
        a[i] = v;
        answer = answer.max(short(a, free, c, ends, nodes));
    }
    a[i] = 0;
    free[i] = true;
    answer
}
fn check_gap(b: &[I], s: &[I], c: I, mut ends: Scores, nodes: &mut u64) -> I {
    // A run endpoint in the interior of the outer line saves the entire
    // intercept, at every slope.
    if !cfg!(omit_slack) {
        for k in 1..=4 {
            ends[(k - 1) as usize] -= k * (k - 1) / 2;
        }
    }
    let mut best = 0;
    for g in 10..40 {
        let mut a = vec![0; 62 + g];
        a[..51].copy_from_slice(b);
        a[g + 51..].copy_from_slice(s);
        best = best.max(short(&mut a, &mut [true; 101], c, ends, nodes));
    }
    best
}
fn main() {
    assert!(cfg!(debug_assertions));
    let mut words = vec![Vec::new(); 8];
    for n in 0..177147 {
        let mut t = n;
        let a: Vec<I> = (0..11)
            .map(|_| {
                let r = t % 3;
                t /= 3;
                r
            })
            .collect();
        let k = sum(&a);
        if !(1..=7).contains(&k) {
            continue;
        }
        let p = support(&a);
        let u = usage(&p);
        if (1..=10).all(|d| u[d] <= limit(d)) {
            words[k as usize].push((a, p))
        }
    }
    let mut max1 = 0;
    let mut max2 = 0;
    let mut max3 = 0;
    let mut nodes = 0;
    let mut branches = 0;
    let mut uncut = 0;
    let input = include_str!(concat!(env!("TARGET_DIR"), "/rank-no-two-eight.txt"));
    assert_eq!(input.lines().count(), 22);
    for (r, row) in input.lines().take(21).enumerate() {
        let fields: Vec<_> = row.split_whitespace().collect();
        assert_eq!(fields[4], "positive:");
        assert_eq!(fields[6], "double:");
        let pos: u64 = fields[5].trim_end_matches(',').parse().unwrap();
        let dbl: u64 = fields[7].parse().unwrap();
        assert!(pos >> 51 == 0 && dbl & !pos == 0);
        let b: Vec<I> = (0..51)
            .map(|i| ((pos >> i & 1) + (dbl >> i & 1)) as I)
            .collect();
        let br = rev(&b);
        assert!(sum(&b) <= 10 && sum(&b[20..31]) == 8);
        let t = support(&b);
        let one = bound(
            near(&b),
            58 - sum(&b),
            6,
            charge(&b, 6),
            add(side(&b, &[], 6), side(&br, &[], 6)),
        );
        max1 = max1.max(one);
        assert!(one < 532);
        let ok: Vec<Vec<_>> = words
            .iter()
            .map(|group| {
                group
                    .iter()
                    .filter(|(_, w)| together(&t, w).is_some())
                    .collect()
            })
            .collect();
        for (s, q) in &ok[7] {
            branches += 1;
            let c = (1..=7)
                .rev()
                .find(|&k| ok[k].iter().any(|(_, w)| together(q, w).is_some()))
                .unwrap() as I;
            assert!(c >= 3);
            let sr = rev(s);
            let ar = side(&b, s, c);
            let al = side(&br, &sr, c);
            let dr = side(s, &b, c);
            let dl = side(&sr, &br, c);
            let m = bound(
                near(&b) + near(s),
                51 - sum(&b),
                c,
                charge(&b, c),
                add(add(ar, al), add(dr, dl)),
            );
            let g = check_gap(&b, s, c, add(al, dr), &mut nodes).max(check_gap(
                &br,
                &sr,
                c,
                add(ar, dl),
                &mut nodes,
            ));
            max2 = max2.max(m);
            max3 = max3.max(g);
            if m >= 532 || g >= 532 {
                uncut += 1;
                if uncut <= 12 {
                    println!("uncut {} s={s:?} c={c} m={m} g={g}", r + 1);
                }
            }
        }
        println!("row={} branches={branches} one={max1} middle={max2} short={max3} uncut={uncut} nodes={nodes}",r+1);
    }
    assert_eq!(branches, 1943);
    assert_eq!(uncut, 0);
}
