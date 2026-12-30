//! Triple-period and unknown-length tests for the prescribed gate-edge mismatch curve.
const N: usize = 2187;
const LAST: usize = N / 2;
type Table = [i64; LAST + 1];

fn table(j: usize, period: usize) -> i64 {
    let mut term = 1_000_000_000_000_i128;
    let mut sum = term;
    for step in 1_i128..=8 {
        term = term * (710 * j as i128).pow(2)
            / ((113 * period as i128).pow(2) * (2 * step) * (2 * step - 1));
        if step % 2 == 1 {
            sum -= term;
        } else {
            sum += term;
        }
    }
    i64::try_from(sum.div_euclid(1_000_000)).unwrap()
}

fn kernel(t: &Table, weights: &[(usize, i64)]) -> Table {
    assert!(weights.iter().all(|&(k, w)| k > 0 && k <= LAST && w > 0));
    std::array::from_fn(|j| {
        weights
            .iter()
            .map(|&(k, w)| {
                let i = k * j % N;
                w * t[i.min(N - i)]
            })
            .sum()
    })
}

fn window(m: i64, c: i64, r: i64) -> i64 {
    let q = m + 3;
    let first = (84 + c) * q;
    let second = c * q * q + 336 * (q - 1);
    second - (2 * r + 1) * first + N as i64 * r * (r + 1)
}

fn mass(m: usize, c: i64) -> i64 {
    (84 + c) * (83 + c) - 252 - 2 * c * m as i64
}

// All entries through m are provisionally filled at their prescribed values.
// Each extra tail pair is charged at the largest still unpriced kernel value.
fn budget(h: &Table, m: usize, c: i64) -> i64 {
    let peak = *h[m + 1..].iter().max().unwrap();
    let w = 84 + c;
    let mut b = w * h[0] + mass(m, c) * peak + 2 * w * w * (h[0] / 1_000_000);
    for (j, v) in h.iter().enumerate().take(m + 1).skip(1) {
        b += 2 * v * (c + 6 * 7_usize.saturating_sub(j) as i64);
    }
    b
}

fn force(h: &Table, start: usize, m: usize, c: i64, expected: i64) {
    let peak = *h[m + 1..].iter().max().unwrap();
    let slice = &h[start + 1..=m];
    assert!(slice.iter().all(|&v| v < peak));
    let gap = -budget(h, m, c);
    let mut prices: Vec<_> = slice.iter().map(|&v| 2 * (peak - v)).collect();
    prices.sort_unstable_by(|a, b| b.cmp(a));
    let mut units = 0;
    let mut paid = 0;
    for price in prices {
        for _ in 0..c {
            paid += price;
            units += 1;
            if paid >= gap {
                assert!(paid - price < gap);
                assert_eq!(units, expected);
                println!(
                    "c={c}, {}..={m}, gap={gap}, loss>={units}, rises>={}",
                    start + 1,
                    (units + c - 1) / c
                );
                return;
            }
        }
    }
    panic!("not enough overlap capacity");
}

// At weight 87 the endpoints of a 725-bit window constrain each other.
// G is a fixed lookup on six-bit blocks. Bit zero is the earliest site.
const G: [i32; 64] = [
    0, 0, 364, 0, 0, 158, 0, 0, 0, 148, 0, 0, 0, 167, -278, -168, 0, -424, 0, 36, -188, -97, 0, 0,
    0, 284, -71, 337, 0, 324, -73, 0, -261, -564, 640, 0, 0, 130, 0, 0, 0, -40, 381, 271, 0, 0, 0,
    0, 0, -680, 0, -326, 0, -233, -42, 0, 0, 0, 0, 70, 0, 56, 271, 100,
];

fn transition(e: i32, x: usize, y: usize) -> i32 {
    let bit = |v: usize, j: usize| ((v >> j) & 1) as i32;
    let a = bit(x, 0);
    let b = bit(y, 0);
    let q = 1276 * a * b - 768 * a * bit(y, 1);
    let k = -59 - 182 * a + 2044 * b - 768 * bit(y, 1) - 38 * bit(x, 4) + 178 * bit(x, 5);
    let mut score = -1504 * b + q + G[x] - G[y] + e * k;
    for (i, (u, v)) in [
        (-82, -2010),
        (74, -2180),
        (430, -1428),
        (342, -636),
        (540, -656),
    ]
    .into_iter()
    .enumerate()
    {
        let z = bit(x, i + 1);
        let i = i + 1;
        let pair = if (2..=4).contains(&i) {
            b * bit(y, i)
        } else {
            a * z
        };
        score += u * pair + v * b * z;
    }
    119 * e * e - score
}

fn check_window_edges() {
    let id = |e: i32, x: usize, y: usize| (e + 18) as usize * 1024 + 32 * x + y;
    let mut edges = Vec::new();
    for e in -18..=19 {
        for x in 0..64 {
            for y in 0..64 {
                let next = e + (x % 2) as i32 - (y % 2) as i32;
                if (-18..=19).contains(&next) {
                    edges.push((
                        id(e, x % 32, y % 32),
                        id(next, x / 2, y / 2),
                        transition(e, x, y),
                    ));
                }
            }
        }
    }
    assert_eq!(edges.len(), 153600);
    let mut p = vec![0_i32; 38 * 1024];
    // Only the edge inequalities on the resulting vector enter the proof.
    for _ in 0..27 {
        let mut next = p.clone();
        for &(i, j, h) in &edges {
            next[j] = next[j].min(p[i] + h);
        }
        p = next;
    }
    let mut tight = 0;
    for (i, j, h) in edges {
        assert!(p[i] + h >= p[j]);
        if p[i] + h == p[j] {
            tight += 1;
        }
    }
    assert_eq!(tight, 15715);
    // d is A_724 - 3. A negative total around a closed walk is impossible.
    for d in -3..=0 {
        let a = |j: usize| 3 + 6 * 7_usize.saturating_sub(j) as i64 + if j == 724 { d } else { 0 };
        let first = 29 * N as i64 - 87 * 725;
        let energy = 29 * 29 * N as i64 - 58 * 87 * 725
            + 725 * 87
            + 2 * (1..725).map(|j| (725 - j) as i64 * a(j)).sum::<i64>();
        let inside = |r: usize| {
            29 * 87
                - (0..725)
                    .map(|i| if r == i { 87 } else { a(r.abs_diff(i)) })
                    .sum::<i64>()
        };
        let outside = |r: usize| 29 * 87 - (r + 1..725).map(a).sum::<i64>();
        let mut score = -1504 * 87 - 59 * first - 182 * inside(0) + 2044 * outside(0)
            - 768 * outside(1)
            - 38 * inside(4)
            + 178 * inside(5);
        for (i, (u, v)) in [
            (-82, -2010),
            (74, -2180),
            (430, -1428),
            (342, -636),
            (540, -656),
        ]
        .into_iter()
        .enumerate()
        {
            score += u * a(i + 1) + v * a(724 - i);
        }
        assert_eq!((first, energy), (348, 720 + 2 * d));
        assert_eq!(119 * energy - score, -2442 + 3342 * d);
        assert!(119 * energy - score < 0);
    }
}

// For fixed prefix 746, a tail overlap at 746+t consumes this much of B.
fn tail_prices(h: &Table) -> Vec<i64> {
    let tail = &h[747..];
    let peak = *tail.iter().max().unwrap();
    tail.iter().map(|&v| 2 * (peak - v)).collect()
}

fn check_readings(h: &Table) {
    let b = budget(h, 746, 4);
    let prices = tail_prices(h);
    assert_eq!(b, 3_084_994_549_904);
    for (count, floor, cap) in [(11, 1_040_425_172_490, 2), (22, 775_681_103_868, 3)] {
        assert_eq!(prices[..count].iter().min(), Some(&floor));
        assert_eq!(b / floor, cap);
        println!("747..={}, at most {cap} overlaps", 746 + count);
    }
}

// Each of the two directed probes either falls in a long gap or pays for a
// genuine tail pair. Account for a second use at either end via gap length.
fn check_gaps(table: &Table) {
    let h = kernel(
        table,
        &[
            (2, 6832852),
            (5, 2534298),
            (8, 878762),
            (11, 183783),
            (20, 10343),
            (25, 5344),
            (32, 3354),
            (35, 2302),
            (40, 417),
        ],
    );
    let b = budget(&h, 746, 4);
    assert_eq!(b, 304_202_233_146_128);
    let prices = tail_prices(&h);
    assert!(prices[..116].windows(2).all(|a| a[0] > a[1]));
    let d = |j: usize| prices[j - 1];
    let span_mass = N as i64 - 2 * 88 + 40;
    for (limit, pivot, slope_at, count) in [(97, 76, 97, 49), (110, 80, 110, 18), (116, 82, 113, 1)]
    {
        let p = d(pivot);
        let discount = 4 * (pivot + 1..=limit).map(|j| p - d(j)).sum::<i64>();
        let q = 2 * p - d(slope_at);
        let scale = slope_at as i64 - 2;
        assert!(q > 0);
        for g in 1..=limit {
            assert!(scale * (2 * p - d(g)) <= q * (g as i64 - 2).max(0));
        }
        let demand = |n: i64| scale * ((176 - n) * p - discount - b) - span_mass * q;
        assert!(demand(count - 1) > 0 && demand(count) <= 0);
        println!("gap > {limit}: directed probes >= {count}");
    }
}

// The 729-site Cauchy test and unused mass apply before the period is known.
fn check_short_periods() {
    assert!((1..729).all(|j| (16 * j) % 729 != 0));
    for k in 2..=4_i64 {
        let n = 729 * k;
        let s = 1044.min(n / 2 - 1);
        for w in 28 * k..=n / 2 {
            let c = w - 28 * k;
            let second = c * 729 * 729 + 112 * k * 729 - 224 * k;
            let free = w * (w - 1) - 84 * k - 2 * s * c;
            let centered = second - 58 * 729 * w + 29 * 29 * n;
            assert_eq!(centered, 729 * (729 - 58) * (c - k) - 224 * k);
            if centered >= 0 && free >= 0 {
                assert_eq!(k, 4);
                assert!(c == 5 || c == 6);
            }
        }
    }
}

// Beyond 1044 we bound the two unknown overlaps jointly. The last unpriced
// lag is the diameter; its ordered mass must appear only once.
fn check_fourth_period() {
    const L: usize = 2916;
    const END: usize = L / 2;
    const WEIGHTS: [(usize, i64); 10] = [
        (2, 11030),
        (5, 4850),
        (8, 2381),
        (11, 920),
        (16, 360),
        (19, 275),
        (22, 120),
        (27, 40),
        (30, 20),
        (35, 5),
    ];
    let t: [i64; END + 1] = std::array::from_fn(|j| table(j, L));
    let h: [i64; END + 1] = std::array::from_fn(|j| {
        WEIGHTS
            .iter()
            .map(|&(k, b)| {
                let u = k * j % L;
                b * t[u.min(L - u)]
            })
            .sum()
    });
    assert_eq!(h[0], 20_001_000_000);
    let peak = *h[1047..].iter().max().unwrap();
    assert_eq!(peak, 7_824_721_330);
    assert_eq!(peak, h[1200]);
    let a = 2 * (peak - h[1045]);
    let b = 2 * (peak - h[1046]);
    assert_eq!((a, b), (12_533_984_410, 12_204_748_480));
    assert!(a > b && b > 0);
    for (c, mass, bound) in [(5_i64, 2796, 84_988_387_302), (6, 942, -20_571_756_388_980)] {
        let w = 112 + c;
        let mut available = w * (w - 1);
        let mut budget = w * h[0] + 40_002 * w * w;
        for (j, &v) in h.iter().enumerate().take(1045).skip(1) {
            let overlap = c + 8 * 7_usize.saturating_sub(j) as i64;
            available -= 2 * overlap;
            budget += 2 * v * overlap;
        }
        assert_eq!(available, mass);
        budget += available * peak;
        assert_eq!(budget, bound);
        if c == 6 {
            assert!(budget < 0);
            continue;
        }
        assert_eq!(budget / b, 6);
        assert_eq!(7 * b - budget, 444_852_058);
        assert_eq!((budget - 5 * a) / b, 1);
        assert_eq!((budget - 5 * b) / a, 1);
        assert_eq!(4 * w - 2 * 6, 456);
        assert_eq!(2 * (w - 3), 228);
        assert_eq!(2 * (w - 1), 232);
        println!("L={L}, w={w}, two-lag overlap cap 6, one plateau leaves at most 1");
    }
}

fn main() {
    check_short_periods();
    check_fourth_period();
    let table: Table = std::array::from_fn(|j| table(j, N));
    assert_eq!(table[0], 1_000_000);
    assert_eq!(window(363, 2, 14), -62_982);
    check_window_edges();
    // The cyclic half-mismatch is subadditive. Every representative lag
    // is a sum of at most four lags in 0..=363, each costing at most 84.
    assert_eq!(LAST.div_ceil(363), 4);
    for c in 13..=1009_i64 {
        let lower = 2 * (LAST - 363) as i64 * (c - 252).max(0);
        assert!(mass(363, c) < lower);
    }
    let h363 = kernel(&table, &[(3, 2529), (4, 3624), (5, 1888), (6, 1959)]);
    let h453 = kernel(&table, &[(3, 5101), (4, 2585), (5, 2314)]);
    let h724 = kernel(&table, &[(2, 1)]);
    let h747 = kernel(
        &table,
        &[
            (2, 521953),
            (5, 239455),
            (8, 130752),
            (11, 67263),
            (14, 29264),
            (17, 8878),
            (22, 1507),
            (27, 502),
            (32, 225),
            (37, 136),
            (40, 66),
        ],
    );
    for (m, lo, h) in [(363, 9, &h363), (453, 7, &h453), (724, 5, &h724)] {
        let mut last = 0;
        for c in lo..=12 {
            if mass(m, c) < 0 {
                continue;
            }
            assert!(budget(h, m, c) < 0);
            last = c;
        }
        assert_eq!(
            last,
            match m {
                363 => 12,
                453 => 9,
                724 => 5,
                _ => unreachable!(),
            }
        );
        println!(
            "m={m}, c={lo}..={last}, budget at {lo} = {}",
            budget(h, m, lo)
        );
    }
    force(&h453, 363, 453, 7, 13);
    force(&h453, 363, 453, 8, 232);
    force(&h724, 453, 724, 5, 203);
    force(&h724, 453, 724, 6, 598);
    force(&h747, 724, 747, 4, 2);
    check_readings(&h747);
    check_gaps(&table);

    let total = 1457 * 56 - 8 * (1..=6).sum::<i64>();
    assert_eq!(total, 81424);
    assert!(58 * 1400 < total && total < 59 * 1399);
    assert!((1..729).all(|i| 16 * i % 729 != 0));
    assert_eq!(4 * 729, 2916);
}
