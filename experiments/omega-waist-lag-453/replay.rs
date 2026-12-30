// Integer witnesses for the periodic binary mismatch profile. No inputs or dependencies.
const N: usize = 1458;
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
fn cost(window: usize) -> i64 {
    let mut value = 0;
    for (mask, weight) in MASKS.into_iter().zip(WEIGHTS) {
        let hit = |s: usize| (window >> s) & mask == mask;
        if hit(0) && !(1..=6).any(hit) {
            value += weight;
        }
    }
    if window & 255 == 127 {
        value += 14;
    }
    if window & 1 != 0 {
        for (j, a) in LOCAL.into_iter().enumerate() {
            if window >> j & 1 != 0 {
                value -= a;
            }
        }
    }
    value
}

fn check_potential() {
    let edges: [i64; 4096] = std::array::from_fn(cost);
    let mut p = [0; 2048];
    for pass in 1..=37 {
        let mut next = p;
        for (w, &price) in edges.iter().enumerate() {
            let v = w & 2047;
            next[v] = next[v].min(p[w >> 1] + price);
        }
        assert_eq!(p == next, pass == 37);
        p = next;
    }
    let mut zeros = 0;
    for (w, price) in edges.into_iter().enumerate() {
        let slack = price + p[w >> 1] - p[w & 2047];
        assert!((0..=26).contains(&slack));
        zeros += usize::from(slack == 0);
    }
    assert_eq!(zeros, 2095);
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

fn main() {
    check_weights();
    check_four_marks();
    check_potential();
    check_pairs();
    println!("At lag 363 only weight 59 survives complementation; lag 453 excludes it.");
}
