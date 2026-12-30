// Integer witnesses for the periodic binary mismatch profile. No inputs or dependencies.
const N: usize = 1458;
const QUADS: [usize; 10] = [15, 23, 27, 29, 39, 43, 51, 45, 53, 57];
const QUAD_WEIGHTS: [i64; 10] = [44, 40, 38, 40, 36, 36, 32, 38, 36, 36];
const QUAD_LOCAL: [i64; 11] = [-23, 23, 23, 21, 19, 19, -15, -13, -18, -7, -14];
const MASKS: [usize; 10] = [7, 11, 13, 19, 21, 25, 35, 37, 41, 49];
const WEIGHTS: [i64; 10] = [9, 9, 9, 7, 8, 7, 4, 4, 4, 2];
const LOCAL: [i64; 9] = [-3, 6, 6, 6, 4, 1, -6, -14, -1];
const PAIR: [i64; 10] = [0, 8, 8, 8, 6, 4, 2, -3, -2, -1];

fn overlap(c: i64, j: usize) -> i64 {
    if j == 0 {
        56 + c
    } else {
        c + 4 * 7_usize.saturating_sub(j) as i64
    }
}

fn missing(c: i64, m: usize) -> i64 {
    (56 + c).pow(2) - (56 + c) - 2 * (1..=m).map(|j| overlap(c, j)).sum::<i64>()
}

fn norm_bound(m: usize, c: i64, knots: [i64; 28]) -> (i64, i64, i64, i64) {
    let h: [i64; N] = std::array::from_fn(|i| {
        let d = i.min(N - i);
        let (k, r) = (d / 27, (d % 27) as i64);
        if k == 27 {
            27 * knots[k]
        } else {
            (27 - r) * knots[k] + r * knots[k + 1]
        }
    });
    let correlation = |j: usize| (0..N).map(|i| h[i] * h[(i + j) % N]).sum::<i64>();
    let observed = overlap(c, 0) * correlation(0)
        + 2 * (1..=m).map(|j| overlap(c, j) * correlation(j)).sum::<i64>();
    let cap = (m + 1..=N / 2).map(correlation).max().unwrap();
    let mass = missing(c, m);
    assert!(mass >= 0 && observed + mass * cap < 0);
    (mass, correlation(0), cap, observed + mass * cap)
}

fn check_weights() {
    // For m=363 every distance through 729 needs at most three observed steps.
    for c in 5..=673 {
        assert!(missing(c, 363) < 731 * (c - 112).max(0));
    }
    assert_eq!(
        norm_bound(
            363,
            4,
            [
                21, 14, 7, 4, 2, 1, -3, -3, -5, -8, -8, -12, -15, -11, 0, 6, 2, 3, 2, 2, 3, 3, 5,
                4, 4, 3, -5, -9
            ]
        ),
        (468, 50_392_476, 13_824_446, -177_700_400)
    );
    assert_eq!(
        norm_bound(
            453,
            3,
            [
                56, 49, 34, 20, 11, 3, -6, -15, -21, -26, -31, -34, -33, -31, -28, -21, -8, 9, 20,
                19, 11, 6, 6, 8, 8, 8, 9, 10
            ]
        ),
        (536, 534_552_282, 133_103_268, -29_704_566)
    );
}

fn check_four_marks() {
    for gaps in [[364, 364, 365, 365], [364, 364, 364, 366]] {
        for mask in MASKS {
            let offsets: Vec<_> = (0..6).filter(|&i| mask >> i & 1 == 1).collect();
            assert_eq!(offsets.len(), 3);
            let mut counts = [0; 364];
            for gap in gaps {
                for &u in &offsets {
                    for &v in &offsets {
                        let j = gap + u - v;
                        if j <= 363 {
                            counts[j] += 1;
                        }
                    }
                }
            }
            assert!(counts[359..].iter().max().unwrap() > &2);
        }
    }
}

// The newest bit is bit zero. Each window is a directed edge between eleven-bit states.
fn cost(window: usize, masks: [usize; 10], weights: [i64; 10], local: &[i64], run: i64) -> i64 {
    let mut value = 0;
    for (mask, weight) in masks.into_iter().zip(weights) {
        let hit = |s: usize| (window >> s) & mask == mask;
        if hit(0) && !(1..=6).any(hit) {
            value += weight;
        }
    }
    if window & 255 == 127 {
        value += run;
    }
    if window & 1 != 0 {
        for (j, a) in local.iter().enumerate() {
            if window >> j & 1 != 0 {
                value -= a;
            }
        }
    }
    value
}

fn check_potential<const STATES: usize>(
    cost: fn(usize) -> Option<i64>,
    stable: usize,
    max_slack: i64,
    zero_count: usize,
) {
    let edges: Vec<_> = (0..2 * STATES)
        .filter_map(|w| cost(w).map(|c| (w, c)))
        .collect();
    let mut p = [0; STATES];
    for pass in 1..=stable {
        let mut next = p;
        for &(w, price) in &edges {
            let v = w % STATES;
            next[v] = next[v].min(p[w >> 1] + price);
        }
        assert_eq!(p == next, pass == stable);
        p = next;
    }
    if STATES == 4096 {
        assert_eq!(edges.len(), 7884);
        assert_eq!(p.iter().min(), Some(&-186));
    }
    let mut zeros = 0;
    for &(w, price) in &edges {
        let slack = price + p[w >> 1] - p[w % STATES];
        assert!((0..=max_slack).contains(&slack));
        zeros += usize::from(slack == 0);
    }
    assert_eq!(zeros, zero_count);
}

fn pair(j: usize) -> i64 {
    PAIR.get(j).copied().unwrap_or(0)
}

fn check_pairs() {
    for i in 1..=6 {
        for j in 1..=6 {
            if i + j >= 7 {
                assert!(pair(i) + pair(j) + 2 * pair(i + j) <= 8);
            }
        }
    }
    let block = (1..=6).map(|j| (7 - j) as i64 * pair(j)).sum::<i64>() - 28;
    assert_eq!(block, 120);
    let extra: [i64; 7] = std::array::from_fn(|i| {
        let d = i + 1;
        -4 + (d..=d + 6).map(pair).sum::<i64>() + (8 - d..=6).map(pair).sum::<i64>()
    });
    assert_eq!(extra, [29, 21, 16, 14, 16, 20, 26]);
    for i in 0..7 {
        for j in 0..i {
            assert!(extra[i] + extra[j] + pair(i - j) <= 58);
        }
    }
    for c in 0..=2 {
        let score = |v: &[i64]| {
            v.iter()
                .enumerate()
                .map(|(j, a)| a * overlap(c, j))
                .sum::<i64>()
        };
        let lower = score(&LOCAL) - 3 * WEIGHTS.iter().sum::<i64>();
        assert_eq!(lower, 35 - c);
        assert!(lower > 2 * 14);
        let exact = score(&PAIR) - 4 * overlap(c, 0);
        assert_eq!(exact, 368 + 26 * c);
        assert!(exact > 3 * block + 29 * c);
        println!(
            "c={c}: 14 runs >= {lower}; pair score {exact} > {}",
            3 * block + 29 * c
        );
    }
}

// A table shared by the tail budget and the positive-spectrum example.
// Only the second application needs a trigonometric error estimate.
fn table(i: usize) -> i64 {
    let t = i.min(N - i) as i128;
    let mut term = 1_000_000_000_000_i128;
    let mut value = term;
    for r in 1..=8 {
        term = term * (355 * t).pow(2) / ((113_i128 * 729).pow(2) * (2 * r) * (2 * r - 1));
        value += if r % 2 == 0 { term } else { -term };
    }
    i64::try_from(value.div_euclid(1_000_000)).unwrap()
}

fn correlation(t: &[i64; N], modes: &[(usize, i64)]) -> Vec<i64> {
    let h: [i64; N] = std::array::from_fn(|i| {
        let sum = modes.iter().map(|&(k, b)| b * t[i * k % N]).sum::<i64>();
        (sum + 500_000).div_euclid(1_000_000)
    });
    (0..=N / 2)
        .map(|j| (0..N).map(|i| h[i] * h[(i + j) % N]).sum())
        .collect()
}

fn check_deficits(t: &[i64; N]) {
    let r = correlation(t, &[(2, 108), (3, 56), (5, 47), (8, 31), (11, 15)]);
    let cap = *r[488..].iter().max().unwrap();
    let budget = 59 * r[0]
        + 2 * (1..=363).map(|j| overlap(3, j) * r[j]).sum::<i64>()
        + missing(3, 363) * cap;
    let prices: Vec<_> = r[364..=487].iter().map(|v| 2 * (cap - v)).collect();
    let top = *prices.iter().max().unwrap();
    let need = 3 * prices.iter().sum::<i64>() - budget;
    assert_eq!((missing(3, 363), cap, budget), (1076, 5154645, 7928666228));
    assert_eq!(
        (*prices.iter().min().unwrap(), top, need),
        (16470762, 25928222, 985994410)
    );
    let units = (need + top - 1) / top;
    assert_eq!((units, (units + 2) / 3), (39, 13));
    println!(
        "After lag 363 at least 13 lags through 487 exceed the mismatch plateau by a combined >=39/729."
    );
}

fn check_tail(t: &[i64; N]) {
    const MODES: [(usize, i64); 9] = [
        (2, 10886),
        (3, 8737),
        (6, 3212),
        (9, 1827),
        (12, 1117),
        (15, 660),
        (18, 332),
        (23, 116),
        (28, 52),
    ];
    let r = correlation(t, &MODES);
    let observed = 59 * r[0] + 2 * (1..=452).map(|j| overlap(3, j) * r[j]).sum::<i64>();
    let cap = *r[453..].iter().max().unwrap();
    let budget = observed + cap * missing(3, 452);
    assert_eq!(
        (missing(3, 452), cap, budget),
        (542, 36_495_190_472, 72_155_876_984)
    );
    // A pair at a missing distance costs twice the loss from the cap.
    let cost = |j: usize| if j <= 452 { 0 } else { 2 * (cap - r[j]) };
    for (end, expected, limit) in [
        (459, 72_890_705_932, 0),
        (478, 37_095_731_962, 1),
        (487, 24_300_079_200, 2),
    ] {
        let unit = (453..=end).map(cost).min().unwrap();
        assert_eq!(unit, expected);
        assert_eq!(budget / unit, limit);
    }
    // Two copies give sixteen distinct cross pairs; charge only unobserved lags.
    let mut cheapest = i64::MAX;
    for shape in QUADS {
        let offsets: Vec<_> = (0..6).filter(|i| shape >> i & 1 != 0).collect();
        for d in 453..=511 {
            let mut total = 0;
            for &u in &offsets {
                for &v in &offsets {
                    total += cost(d + u - v);
                }
            }
            cheapest = cheapest.min(total);
        }
    }
    assert_eq!(cheapest, 75_165_198_900);
    assert!(cheapest > budget);
    let first_run = [0, 1, 2, 3];
    let next_cost = first_run
        .iter()
        .map(|&i| first_run.iter().map(|&j| cost(512 + i - j)).sum::<i64>())
        .sum::<i64>();
    assert!(next_cost <= budget);
    println!(
        "Through 452 the first seven missing overlaps vanish; a marked quartet repeats at distance >=512."
    );
}

// Integer completion of the pair data, not a binary realization.
fn check_completion(t: &[i64; N]) {
    let extra = [
        6, 13, 19, 26, 32, 38, 45, 51, 58, 64, 70, 75, 80, 85, 89, 94, 99, 104, 109, 114, 119, 123,
        174, 178, 181, 185, 188, 192, 195, 199, 202, 206,
    ];
    let a: [i64; N] = std::array::from_fn(|i| {
        let j = i.min(N - i);
        if j <= 452 {
            return overlap(3, j);
        }
        let s = N / 2 - j;
        if s == 0 {
            return 2;
        }
        i64::from(s <= 207) + i64::from((173..=206).contains(&s)) + i64::from(extra.contains(&s))
            - i64::from([131, 148, 164].contains(&s))
            + if j == 519 {
                2
            } else if j == 524 {
                -2
            } else {
                0
            }
    });
    let verify = |a: &[i64; N], minimum: i64, examples: &[[usize; 4]], gap: usize| {
        assert_eq!(a.iter().sum::<i64>(), 59 * 59);
        assert!(a.iter().all(|&v| v >= 0));
        assert_eq!(a[729], 2);
        for j in 1..N {
            assert_eq!(a[j], a[N - j]);
            if j <= 452 {
                assert_eq!(a[j], overlap(3, j));
            }
        }
        let counts: [i64; 18] = [0, 0, 3, 2, 4, 1, 3, 5, 5, 3, 4, 4, 4, 4, 6, 4, 3, 4];
        assert_eq!(counts.iter().sum::<i64>(), 59);
        // Each partial placement is checked separately against all lag and residue capacities.
        for quartet in examples {
            let sites: [usize; 8] = std::array::from_fn(|i| quartet[i % 4] + (i / 4) * gap);
            assert!(sites.windows(2).all(|w| w[0] < w[1]) && sites[7] < N);
            for j in 1..N {
                let pairs = sites
                    .iter()
                    .filter(|&&i| sites.contains(&((i + j) % N)))
                    .count();
                assert!(pairs as i64 <= a[j]);
            }
            for (i, &n) in counts.iter().enumerate() {
                assert!(sites.iter().filter(|&&s| s % 18 == i).count() as i64 <= n);
            }
        }
        for k in 0..18 {
            let folded = a[k..].iter().step_by(18).sum::<i64>();
            let expected = (0..18)
                .map(|i| counts[i] * counts[(i + k) % 18])
                .sum::<i64>();
            assert_eq!(folded, expected);
        }
        let least = (0..=N / 2)
            .map(|k| {
                let score = (0..N).map(|i| a[i] * t[(i * k) % N]).sum::<i64>();
                (score, k)
            })
            .min()
            .unwrap();
        assert_eq!(least, (minimum, 2));
        assert!(least.0 > 2 * 59 * 59);
    };
    verify(&a, 28_204, &[], 0);
    assert!(a[7..=729].iter().all(|v| (0..=3).contains(v)));

    let edit = |changes: &[(usize, i64)]| {
        let mut b = a;
        for &(j, v) in changes {
            b[j] += v;
            b[N - j] += v;
        }
        b
    };
    let second = edit(&[(551, 1), (547, -1)]);
    verify(&second, 97_140, &[[2, 3, 4, 6]], 551);
    let excess = |x: &[i64; N]| (7..729).map(|j| (x[j] - 3).max(0)).sum::<i64>();
    assert_eq!((second[551], excess(&second)), (4, 1));

    let third = edit(&[(537, -1), (561, -1), (555, 2), (562, -1), (554, 1)]);
    verify(&third, 98_008, &[[6, 7, 8, 11], [6, 9, 10, 11]], 555);
    assert_eq!((third[555], excess(&third)), (5, 2));
    assert_eq!(third[556..=565].iter().sum::<i64>(), 8);
    println!(
        "Three lag-452 arrays pass positivity and folding. The last fits the two shapes separately but fails joint counting."
    );
}

fn main() {
    check_weights();
    check_four_marks();
    check_potential::<2048>(|w| Some(cost(w, MASKS, WEIGHTS, &LOCAL, 14)), 37, 26, 2095);
    // A thirteenth bit lets the local graph discard windows violating A_7 = 3.
    check_potential::<4096>(
        |w| {
            ((w & (w >> 7)).count_ones() <= 3).then(|| cost(w, QUADS, QUAD_WEIGHTS, &QUAD_LOCAL, 0))
        },
        33,
        146,
        4072,
    );
    let score = QUAD_LOCAL
        .iter()
        .enumerate()
        .map(|(j, t)| t * overlap(3, j))
        .sum::<i64>();
    assert_eq!(score, 425);
    let once = QUAD_WEIGHTS.iter().sum::<i64>();
    assert_eq!(once, 376);
    assert!(score > once + QUAD_WEIGHTS.iter().max().unwrap());
    let t = std::array::from_fn(table);
    check_deficits(&t);
    check_tail(&t);
    check_completion(&t);
    check_pairs();
    println!("At lag 363 only weight 59 survives complementation; lag 453 excludes it.");
}
