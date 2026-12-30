// Exact integer replay for native launch-tag covers. Each matrix stores twice an action.
use std::collections::{BTreeMap, BTreeSet};
type Q = [i64; 4];
type M = [[i64; 4]; 4];
fn qm(a: Q, b: Q) -> Q {
    let [w, x, y, z] = a;
    let [v, p, q, r] = b;
    [
        w * v - x * p - y * q - z * r,
        w * p + x * v + y * r - z * q,
        w * q - x * r + y * v + z * p,
        w * r + x * q - y * p + z * v,
    ]
}
fn conj(mut a: Q) -> Q {
    for x in &mut a[1..] {
        *x = -*x;
    }
    a
}
fn neg(a: Q) -> Q {
    a.map(|x| -x)
}
fn divq(a: Q, d: i64) -> Q {
    assert!(a.iter().all(|x| x % d == 0));
    a.map(|x| x / d)
}
fn unitmul(a: Q, b: Q) -> Q {
    divq(qm(a, b), 2)
}
fn norm(a: Q) -> i64 {
    a.iter().map(|x| x * x).sum()
}
fn gcd(mut a: i64, mut b: i64) -> i64 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}
fn content(a: Q) -> i64 {
    a.into_iter().fold(0, gcd)
}
fn id() -> M {
    let mut m = [[0; 4]; 4];
    for (i, row) in m.iter_mut().enumerate() {
        row[i] = 2;
    }
    m
}
fn action(a: Q, b: Q) -> M {
    let mut m = [[0; 4]; 4];
    for j in 0..4 {
        let mut e = [0; 4];
        e[j] = 1;
        let c = divq(qm(qm(a, e), conj(b)), 2);
        for i in 0..4 {
            m[i][j] = c[i];
        }
    }
    m
}
fn compose(a: M, b: M) -> M {
    let mut m = [[0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            let n: i64 = (0..4).map(|k| a[i][k] * b[k][j]).sum();
            assert_eq!(n % 2, 0);
            m[i][j] = n / 2;
        }
    }
    m
}
fn numer(m: M, x: Q) -> Q {
    std::array::from_fn(|i| (0..4).map(|j| m[i][j] * x[j]).sum())
}
fn apply(m: M, x: Q) -> Q {
    divq(numer(m, x), 2)
}
fn integral(m: M) -> bool {
    m.iter().flatten().all(|x| x % 2 == 0)
}
fn word_action(w: &[usize], letters: &[M]) -> M {
    w.iter().fold(id(), |m, &k| compose(letters[k], m))
}
fn layers(letters: &[M]) -> Vec<BTreeMap<M, Vec<usize>>> {
    let mut out = vec![BTreeMap::from([(id(), vec![])])];
    for h in 1..=3 {
        let mut next = BTreeMap::new();
        for (m, w) in &out[h - 1] {
            for (k, g) in letters.iter().enumerate() {
                let n = compose(*g, *m);
                next.entry(n).or_insert_with(|| {
                    let mut v = w.clone();
                    v.push(k);
                    v
                });
            }
        }
        out.push(next);
    }
    out
}
fn upto(l: &[BTreeMap<M, Vec<usize>>], h: usize) -> BTreeMap<M, Vec<usize>> {
    let mut all = BTreeMap::new();
    for layer in l.iter().take(h + 1) {
        for (m, w) in layer {
            all.entry(*m).or_insert_with(|| w.clone());
        }
    }
    all
}
fn shell(n: i64) -> Vec<Q> {
    let mut b = 0;
    while (b + 1) * (b + 1) <= n {
        b += 1;
    }
    let mut out = vec![];
    for s in -b..=b {
        for x in -b..=b {
            for y in -b..=b {
                for z in -b..=b {
                    let q = [s, x, y, z];
                    if norm(q) == n {
                        out.push(q);
                    }
                }
            }
        }
    }
    out
}
fn guard(x: Q) -> bool {
    (3 * x[1] - x[2] - 4 * x[3]) % 13 == 0
}
fn swap(x: Q) -> Q {
    assert!(guard(x));
    let t = (3 * x[1] - x[2] - 4 * x[3]) / 13;
    [-x[0], x[1] - 3 * t, x[2] + t, x[3] + 4 * t]
}
fn positive(x: Q) -> bool {
    *x.iter().find(|&&v| v != 0).unwrap() > 0
}
fn support(m: M, reps: &[Q]) -> u32 {
    reps.iter().enumerate().fold(0, |mask, (i, &x)| {
        if numer(m, x) == swap(x).map(|v| 2 * v) {
            mask | (1 << i)
        } else {
            mask
        }
    })
}
fn members(mask: u32, n: usize) -> Vec<usize> {
    (0..n).filter(|i| mask & (1 << i) != 0).collect()
}
fn mincover(masks: &BTreeSet<u32>, n: usize) -> Option<usize> {
    let mut d = vec![usize::MAX; 1 << n];
    d[0] = 0;
    for s in 0..d.len() {
        if d[s] != usize::MAX {
            for &m in masks {
                let t = s | m as usize;
                d[t] = d[t].min(d[s] + 1);
            }
        }
    }
    let ans = d[d.len() - 1];
    (ans != usize::MAX).then_some(ans)
}
#[derive(Clone)]
struct Rule {
    src: i64,
    dst: i64,
    g: M,
}
fn execute(x: Q, rules: &[Rule]) -> (usize, Q, usize) {
    let candidates: Vec<_> = rules
        .iter()
        .enumerate()
        .filter_map(|(i, r)| {
            let v = numer(r.g, x).map(|v| v * r.dst);
            let d = 2 * r.src;
            if v.iter().all(|v| v % d == 0) {
                Some((i, v.map(|v| v / d)))
            } else {
                None
            }
        })
        .collect();
    assert!(!candidates.is_empty(), "halt at {x:?}");
    (candidates[0].0, candidates[0].1, candidates.len())
}
fn main() {
    let minus = [-2, 0, 0, 0];
    let mut axial = vec![];
    for i in 0..4 {
        for sign in [-2, 2] {
            let mut a = [0; 4];
            a[i] = sign;
            axial.push(a);
        }
    }
    let mut a8 = vec![];
    for p in [-1, 1] {
        for q in [-1, 1] {
            for r in [-1, 1] {
                a8.push([1, p, q, r]);
            }
        }
    }
    let u = [1, 1, 1, 1];
    let mut tgrade = BTreeMap::new();
    for a in &axial {
        let mut z = *a;
        for c in 0..3 {
            assert!(tgrade.insert(z, c).is_none());
            z = unitmul(z, u);
        }
    }
    assert_eq!(tgrade.len(), 24);
    for (&a, &ca) in &tgrade {
        for (&b, &cb) in &tgrade {
            assert_eq!(tgrade[&unitmul(a, b)], (ca + cb) % 3);
        }
    }
    let a2: BTreeSet<_> = a8
        .iter()
        .flat_map(|&a| a8.iter().map(move |&b| unitmul(a, b)))
        .collect();
    assert_eq!(a2, tgrade.keys().copied().filter(|z| *z != minus).collect());
    for (&z, &c) in &tgrade {
        if z == minus {
            continue;
        }
        let mut starts = BTreeSet::new();
        for &a in &a8 {
            for &b in &a8 {
                if unitmul(a, b) == z {
                    starts.insert(tgrade[&a]);
                }
            }
        }
        let expected = if c == 0 {
            BTreeSet::from([1, 2])
        } else if c == 1 {
            BTreeSet::from([2])
        } else {
            BTreeSet::from([1])
        };
        assert_eq!(starts, expected);
    }
    println!(
        "factor theorem: A8^2 has 23 units, excludes -1; grade-start choices checked for all 23"
    );
    let mut all = BTreeSet::new();
    let mut diag = BTreeSet::new();
    for (&a, &ca) in &tgrade {
        for (&b, &cb) in &tgrade {
            let m = action(a, b);
            assert_eq!(integral(m), ca == cb);
            all.insert(m);
            if ca == cb {
                diag.insert(m);
            }
        }
    }
    assert_eq!(all.len(), 288);
    assert_eq!(diag.len(), 96);
    let mut letters = vec![];
    for &a in &a8 {
        for &b in &a8 {
            letters.push(action(a, b));
        }
    }
    let diagletters: Vec<_> = letters.iter().copied().filter(|&m| integral(m)).collect();
    assert_eq!(diagletters.len(), 32);
    let l = layers(&letters);
    let dl = layers(&diagletters);
    assert_eq!(
        l.iter().map(|x| x.len()).collect::<Vec<_>>(),
        [1, 64, 287, 288]
    );
    assert_eq!(
        dl.iter().map(|x| x.len()).collect::<Vec<_>>(),
        [1, 32, 95, 96]
    );
    for (label, ll, expected) in [
        ("even", &l, [1, 64, 222, 1]),
        ("odd equal-grade", &dl, [1, 32, 62, 1]),
    ] {
        let mut prev = 0;
        let mut min = vec![];
        let mut cumulative = vec![];
        for h in 0..4 {
            let n = upto(ll, h).len();
            min.push(n - prev);
            cumulative.push(n);
            prev = n;
        }
        assert_eq!(min, expected);
        println!(
            "{label}: exact={:?}; at-most={cumulative:?}; minimal={min:?}",
            ll.iter().map(|x| x.len()).collect::<Vec<_>>()
        );
    }
    assert_eq!(upto(&l, 3).keys().copied().collect::<BTreeSet<_>>(), all);
    assert_eq!(upto(&dl, 3).keys().copied().collect::<BTreeSet<_>>(), diag);
    let minusid = id().map(|r| r.map(|v| -v));
    assert_eq!(
        all.difference(&upto(&l, 2).keys().copied().collect())
            .copied()
            .collect::<Vec<_>>(),
        vec![minusid]
    );
    assert_eq!(
        diag.difference(&upto(&dl, 2).keys().copied().collect())
            .copied()
            .collect::<Vec<_>>(),
        vec![minusid]
    );
    let norm_14 = shell(14);
    assert_eq!(norm_14.len(), 192);
    let full: Vec<_> = norm_14.into_iter().filter(|&x| guard(x)).collect();
    assert_eq!(full.len(), 18);
    let reps: Vec<_> = full.iter().copied().filter(|&x| positive(x)).collect();
    assert_eq!(reps.len(), 9);
    println!(
        "norm14 signed guard shell: {} points; representatives:",
        full.len()
    );
    for (i, &x) in reps.iter().enumerate() {
        println!("  {i}: {x:?} -> {:?}", swap(x));
        assert!(full.contains(&neg(x)));
        assert_eq!(swap(swap(x)), x);
    }
    let mut frequencies = BTreeMap::new();
    for &operator in &all {
        *frequencies.entry(support(operator, &reps)).or_insert(0) += 1;
    }
    assert_eq!(frequencies.len(), 19);
    assert_eq!(frequencies[&0], 270);
    for index in 0..9 {
        assert_eq!(frequencies[&(1 << index)], 1);
    }
    assert!(frequencies
        .iter()
        .all(|(&mask, &count)| mask == 0 || count == 1));
    let masks: BTreeSet<_> = frequencies.keys().copied().collect();
    let maximal: Vec<_> = masks
        .iter()
        .copied()
        .filter(|m| !masks.iter().any(|n| m != n && m & n == *m))
        .map(|m| members(m, 9))
        .collect();
    let expected: BTreeSet<_> = [
        [0, 3],
        [0, 8],
        [1, 5],
        [1, 6],
        [2, 4],
        [2, 7],
        [3, 8],
        [4, 7],
        [5, 6],
    ]
    .into_iter()
    .map(|a| a.to_vec())
    .collect();
    assert_eq!(maximal.iter().cloned().collect::<BTreeSet<_>>(), expected);
    println!("maximal hit masks = {maximal:?}");
    let triangles = [[0, 3, 8], [1, 5, 6], [2, 4, 7]];
    for &m in &masks {
        assert!(
            triangles
                .iter()
                .filter(|tr| tr.iter().any(|i| m & (1 << i) != 0))
                .count()
                <= 1
        );
        assert!(m.count_ones() <= 2);
    }
    assert_eq!(mincover(&masks, 9), Some(6));
    for h in 0..4 {
        let ms: BTreeSet<_> = upto(&l, h).keys().map(|&m| support(m, &reps)).collect();
        println!(
            "norm14 horizon {h}: masks={}, cover={:?}",
            ms.len(),
            mincover(&ms, 9)
        );
        if h >= 2 {
            assert_eq!(ms, masks);
        }
    }
    let hits1 = upto(&l, 1).keys().fold(0, |a, &m| a | support(m, &reps));
    let misses = members(((1 << 9) - 1) ^ hits1, 9);
    assert_eq!(misses, [3, 5, 6, 8]);
    println!("no one-letter/identity realization at indices {misses:?}");
    assert_eq!(support(minusid, &reps), 0);
    for &m in &all {
        for &x in &full {
            let hit = numer(m, x) == swap(x).map(|v| v * 2);
            let ix = reps.iter().position(|&r| r == x || neg(r) == x).unwrap();
            assert_eq!(hit, support(m, &reps) & (1 << ix) != 0);
        }
    }
    let classes: Vec<Vec<usize>> = vec![
        vec![0, 3],
        vec![1, 6],
        vec![8],
        vec![5],
        vec![4, 7],
        vec![2],
    ];
    // Fixed chronological words from the note, in the lexicographic letter index.
    let words = [[1, 43], [20, 62], [40, 47], [16, 23], [1, 35], [64, 64]];
    let mut extended = letters.clone();
    extended.push(id());
    for (class, word) in words.iter().enumerate() {
        for &index in &classes[class] {
            assert_eq!(
                apply(word_action(word, &extended), reps[index]),
                swap(reps[index])
            );
        }
    }
    assert_eq!(
        word_action(&words[4], &extended),
        [[-2, 0, 0, 0], [0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, -2]]
    );
    let tags = [3, 5, 7, 11, 13, 17];
    let mid = [19, 23, 29, 31, 37, 41];
    let dest = [1, 0, 3, 2, 4, 5];
    let mut rules = vec![];
    println!("schedule: letter indices k=8*left+right; factor list {a8:?}; 64=I");
    for c in 0..6 {
        rules.push(Rule {
            src: tags[c],
            dst: mid[c],
            g: extended[words[c][0]],
        });
        println!(
            "  class {:?}: {} --{}--> {} --{}--> {}",
            classes[c], tags[c], words[c][0], mid[c], words[c][1], tags[dest[c]]
        );
    }
    for c in 0..6 {
        rules.push(Rule {
            src: mid[c],
            dst: tags[dest[c]],
            g: extended[words[c][1]],
        });
    }
    for (c, cl) in classes.iter().enumerate() {
        for &i in cl {
            for sign in [-1, 1] {
                let x = reps[i].map(|v| v * sign);
                let start = x.map(|v| v * tags[c]);
                let mut state = start;
                let mut trace = vec![state];
                let mut fired = vec![];
                for tick in 1..=4 {
                    let (ri, next, count) = execute(state, &rules);
                    assert_eq!(count, 1);
                    state = next;
                    trace.push(state);
                    fired.push(ri);
                    if tick == 2 {
                        assert_eq!(state, swap(x).map(|v| v * tags[dest[c]]));
                    }
                    if tick < 4 {
                        assert_eq!(state == start, c == 5 && tick == 2);
                    }
                }
                assert_eq!(state, start);
                println!("  launch index={i}, sign={sign}: rules={fired:?}, full trace={trace:?}");
            }
        }
    }
    // Exhaustive independent guard/primitive controls on five odd squarefree shells.
    let mut states = 0usize;
    let mut guardcases = 0usize;
    for n in [1, 3, 5, 7, 13] {
        let xs = shell(n);
        for &m in &all {
            let d = if integral(m) { 1 } else { 2 };
            for &x in &xs {
                let y = divq(numer(m, x), 2 / d);
                assert_eq!(content(y), 1);
                assert_eq!(norm(y), d * d * n);
                if d == 2 {
                    assert!(y.iter().all(|v| v % 2 != 0));
                }
                for mu in 1..=4 {
                    for src in [1, 2, 3, 5, 7] {
                        for dst in [1, 2, 3, 5] {
                            let actual = y.iter().all(|v| (v * mu * dst) % (d * src) == 0);
                            let predicted = (mu * dst) % (d * src) == 0;
                            assert_eq!(actual, predicted);
                            guardcases += 1;
                        }
                    }
                }
                states += 1;
            }
        }
        let int1: BTreeSet<_> = upto(&l, 1)
            .keys()
            .copied()
            .filter(|&m| integral(m))
            .collect();
        assert_eq!(int1, upto(&dl, 1).keys().copied().collect());
        let int2: BTreeSet<_> = upto(&l, 2)
            .keys()
            .copied()
            .filter(|&m| integral(m))
            .collect();
        assert_eq!(int2, upto(&dl, 2).keys().copied().collect());
        println!("odd squarefree N={n}: {} signed shell points; all 288 denominators/content and guard controls passed",xs.len());
    }
    println!("odd controls: {states} action/input states, {guardcases} exact guard comparisons");
    // G has a nonzero-grade first prefix and raw G^3=I. Odd launch 3 blocks;
    // doubled prime tags make all three prefixes legal without raw normalization.
    let g = action(u, conj(u));
    let gi = letters.iter().position(|&m| m == g).unwrap();
    assert!(!integral(g));
    assert_eq!(word_action(&[gi, gi, gi], &letters), id());
    let mut raw2 = [2, 0, 0, 0];
    let rr = vec![
        Rule { src: 3, dst: 5, g },
        Rule { src: 5, dst: 7, g },
        Rule { src: 7, dst: 11, g },
    ];
    let mut st = [6, 0, 0, 0];
    let mut tr = vec![st];
    for t in 0..3 {
        let (_, next, cnt) = execute(st, &rr);
        assert_eq!(cnt, 1);
        st = next;
        raw2 = apply(g, raw2);
        assert_eq!(st, raw2.map(|v| v * [5, 7, 11][t]));
        tr.push(st);
    }
    assert_eq!(st, [22, 0, 0, 0]);
    println!(
        "odd half-prefix witness: G index={gi}, doubled-prime full path={tr:?}; final readout=+1"
    );
    assert!(numer(g, [3, 0, 0, 0]).iter().any(|v| v % 2 != 0));
    // Same tag on opposite squarefree payloads synchronizes, but cannot serve
    // targets +e0 for both; positive readout must retain sign.
    for n in [1, 3, 5, 7, 13] {
        let x = shell(n)[0];
        assert_eq!(numer(g, neg(x)), neg(numer(g, x)));
    }
    // A non-squarefree control demonstrates why the content hypothesis matters.
    let x = [3, 0, 0, 0];
    let z = [1, 2, 2, 0];
    assert_eq!(norm(x), 9);
    assert_eq!(norm(z), 9);
    assert_eq!(content(x), 3);
    assert_eq!(content(z), 1);
    assert!(x.iter().all(|v| v % 3 == 0));
    assert!(!z.iter().all(|v| v % 3 == 0));
    println!("non-squarefree control N=9: I/3 enabled on (3,0,0,0), blocked on (1,2,2,0)");
    // A sharp odd-squarefree cover saturation contrast: on all eight norm-1
    // signed units with target -x, two actions suffice at 2, but one needs 3.
    let axes: Vec<Q> = (0..4)
        .map(|i| {
            let mut x = [0; 4];
            x[i] = 1;
            x
        })
        .collect();
    for h in 0..4 {
        let masks: BTreeSet<_> = upto(&l, h)
            .keys()
            .map(|&m| {
                axes.iter().enumerate().fold(0, |s, (i, &x)| {
                    if numer(m, x) == x.map(|v| -2 * v) {
                        s | (1 << i)
                    } else {
                        s
                    }
                })
            })
            .collect();
        let got = mincover(&masks, 4);
        assert_eq!(got, [None, None, Some(2), Some(1)][h]);
        println!("odd N=1 full signed shell target -x, horizon {h}: cover={got:?}");
    }
    let x = [3, 2, 0, 0];
    let target = [1, 2, 2, 2];
    assert_eq!(norm(x), 13);
    assert_eq!(norm(target), 13);
    assert!(!all.iter().any(|&m| numer(m, x) == target.map(|v| 2 * v)));
    println!("odd N=13 unreachable target: {x:?} -> {target:?}, all 288 totals excluded");
    check_primitive_scaling(&all);
    check_priority_split(&letters, &all);
    check_three_tick_split(&letters, &upto(&l, 2));
    println!(
        "PASS: all exact assertions; no floating arithmetic or external crate/source dependencies"
    );
}

// For a primitive all-odd input, the content branch is determined by the
// product of input residues and of the signs in a half-entry row.
fn all_odd_content_factor(operator: M, input: Q) -> i64 {
    if integral(operator) {
        return 1;
    }
    let row_products = operator.map(|row| row.into_iter().product::<i64>());
    assert!(row_products.iter().all(|value| *value == row_products[0]));
    let input_product = input.into_iter().product::<i64>();
    if (row_products[0] * input_product).rem_euclid(4) == 1 {
        2
    } else {
        1
    }
}

fn check_primitive_scaling(actions: &BTreeSet<M>) {
    let mut cases = 0;
    for squared_norm in [4, 8, 9, 10, 12, 18, 20, 25, 28, 32, 36, 50, 52] {
        for input in shell(squared_norm)
            .into_iter()
            .filter(|input| content(*input) == 1)
        {
            for &operator in actions {
                let doubled_image = numer(operator, input);
                if squared_norm % 2 == 1 {
                    let denominator = if integral(operator) { 1 } else { 2 };
                    assert_eq!(content(divq(doubled_image, 2 / denominator)), 1);
                } else {
                    let factor = if squared_norm % 4 == 0 {
                        all_odd_content_factor(operator, input)
                    } else {
                        1
                    };
                    assert_eq!(content(divq(doubled_image, 2)), factor);
                }
                cases += 1;
            }
        }
    }
    println!("Primitive non-squarefree and all-odd controls: {cases} action/input cases");
}

fn check_priority_split(letters: &[M], actions: &BTreeSet<M>) {
    let positive = [1, 1, 1, 1];
    let negative = [-1, 1, 1, 1];
    let identity = id();
    let gate = action([1, -1, -1, 1], [1, -1, 1, 1]);
    assert!(letters.contains(&gate));
    let target = [2, 0, 0, 0];
    assert_eq!(apply(gate, positive), target);
    assert_eq!(apply(gate, negative), [1, -1, 1, -1]);

    let rules = [
        Rule {
            src: 3,
            dst: 2,
            g: identity,
        },
        Rule {
            src: 5,
            dst: 7,
            g: identity,
        },
        Rule {
            src: 2,
            dst: 3,
            g: gate,
        },
        Rule {
            src: 1,
            dst: 5,
            g: identity,
        },
    ];
    let (first, middle, count) = execute(positive, &rules);
    assert_eq!((first, middle, count), (2, [3, 0, 0, 0], 2));
    assert_eq!(execute(middle, &rules), (0, target, 2));
    let (first, middle, count) = execute(negative, &rules);
    assert_eq!((first, middle, count), (3, [-5, 5, 5, 5], 1));
    assert_eq!(execute(middle, &rules), (1, [-7, 7, 7, 7], 2));
    assert!(!actions
        .iter()
        .any(|&operator| apply(operator, positive) == target
            && apply(operator, negative) == negative));
    println!("Primitive norm 4: first-enabled split uses one tag with no shared total");
}

fn check_three_tick_split(letters: &[M], two_letter_totals: &BTreeMap<M, Vec<usize>>) {
    let selectors = [
        action([1, -1, -1, 1], [1, -1, -1, -1]),
        action([1, -1, -1, 1], [1, -1, 1, 1]),
    ];
    let minus_identity = id().map(|row| row.map(|entry| -entry));
    let positive = [1, 1, 1, 1];
    let negative = [-1, 1, 1, 1];
    for &selector in &selectors {
        assert!(letters.contains(&selector));
        assert_eq!(content(apply(selector, positive)), 2);
        assert_eq!(content(apply(selector, negative)), 1);
    }
    let mut padded = letters.to_vec();
    let hold = padded.len();
    padded.push(id());
    let mut cases = 0;
    for &positive_target in two_letter_totals
        .keys()
        .chain(std::iter::once(&minus_identity))
    {
        for &negative_target in two_letter_totals
            .keys()
            .chain(std::iter::once(&minus_identity))
        {
            let positive_entry = selectors
                .into_iter()
                .find(|&entry| compose(minus_identity, entry) != positive_target)
                .unwrap();
            let negative_entry = [id(), selectors[0]]
                .into_iter()
                .find(|&entry| compose(minus_identity, entry) != negative_target)
                .unwrap();
            let mut rules = Vec::new();
            for (entry, target, first_source, first_destination, final_destination) in [
                (positive_entry, positive_target, 5, 11, 17),
                (negative_entry, negative_target, 7, 13, 19),
            ] {
                // For an orthogonal action, inverse is its transpose.
                let inverse = std::array::from_fn(|i| std::array::from_fn(|j| entry[j][i]));
                let total = compose(target, inverse);
                let mut word = two_letter_totals[&total].clone();
                word.resize(2, hold);
                let first_multiplier = if first_source == 5 { 2 } else { 1 };
                rules.push(Rule {
                    src: first_source,
                    dst: first_multiplier * first_destination,
                    g: padded[word[0]],
                });
                rules.push(Rule {
                    src: first_destination,
                    dst: final_destination,
                    g: padded[word[1]],
                });
            }
            rules.push(Rule {
                src: 6,
                dst: 5,
                g: positive_entry,
            });
            rules.push(Rule {
                src: 3,
                dst: 7,
                g: negative_entry,
            });
            for (input, target, final_scale, intended) in [
                (positive, positive_target, 17, [4, 0, 1]),
                (negative, negative_target, 19, [5, 2, 3]),
            ] {
                let mut state = input.map(|entry| 3 * entry);
                for index in intended {
                    let (fired, next, _) = execute(state, &rules);
                    assert_eq!(fired, index);
                    state = next;
                }
                assert_eq!(state, apply(target, input).map(|entry| final_scale * entry));
            }
            cases += 1;
        }
    }
    assert_eq!(cases, 288 * 288);
    println!("Primitive norm 4: {cases} pairs of three-tick branch totals executed exactly");
}
