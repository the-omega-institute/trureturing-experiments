use crate::policy;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
pub type Pair = (i64, i64);
pub type Matrix = [[i64; 2]; 2];
pub const M: Matrix = [[0, 1], [1, 1]];
pub const W: Matrix = [[1, 1], [1, 0]];
pub const C: Matrix = [[2, -1], [1, 2]];

pub fn act(matrix: Matrix, (x, y): Pair, modulus: i64) -> Pair {
    let [[a, b], [c, d]] = matrix;
    (
        (a * x + b * y).rem_euclid(modulus),
        (c * x + d * y).rem_euclid(modulus),
    )
}

fn matrix_product(a: Matrix, b: Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][0] * b[0][j] + a[i][1] * b[1][j]))
}

fn product((a, b): Pair, (c, d): Pair) -> Pair {
    (a * c + b * d, a * d + b * c + b * d)
}
fn sum((a, b): Pair, (c, d): Pair) -> Pair {
    (a + c, b + d)
}
fn scaled(k: i64, (a, b): Pair) -> Pair {
    (k * a, k * b)
}
fn norm((a, b): Pair) -> i64 {
    a * a + a * b - b * b
}
fn conjugate((a, b): Pair) -> Pair {
    (a + b, -b)
}

fn bezout(a: i64, b: i64) -> (i64, i64, i64) {
    let (mut r, mut next_r) = (a, b);
    let (mut s, mut next_s) = (1, 0);
    let (mut t, mut next_t) = (0, 1);
    while next_r != 0 {
        let q = r / next_r;
        (r, next_r) = (next_r, r - q * next_r);
        (s, next_s) = (next_s, s - q * next_s);
        (t, next_t) = (next_t, t - q * next_t);
    }
    if r < 0 { (-r, -s, -t) } else { (r, s, t) }
}
pub fn gcd(a: i64, b: i64) -> i64 {
    bezout(a, b).0
}

fn check_decoder(h: Pair) -> bool {
    let (c, d) = h;
    let hc = conjugate(h);
    let n = norm(h);
    let trace = 2 * c + d;
    let (g, r, s) = bezout(n, trace);
    assert!(g == 1 || g == 5);
    assert_eq!(g == 5, n % 5 == 0);
    assert_eq!(product(h, hc), (n, 0));
    assert_eq!(trace * trace - 4 * n, 5 * d * d);
    let first = sum(scaled(r, hc), (s, 0));
    let second = (s, 0);
    assert_eq!(sum(product(first, h), product(second, hc)), (g, 0));
    if g == 5 {
        assert!(n % 25 != 0 && d % 5 != 0);
        assert_eq!(((-c + 2 * d) % 5, trace % 5), (0, 0));
        let delta = (-1, 2);
        assert_eq!(product(delta, ((-c + 2 * d) / 5, trace / 5)), h);
        let (one, a, b) = bezout(d, 5);
        assert_eq!(one, 1);
        let first = sum((a, 0), scaled(b, product(delta, first)));
        let second = sum((-a, 0), scaled(b, product(delta, second)));
        assert_eq!(sum(product(first, h), product(second, hc)), delta);
    }
    g == 5
}

fn kernel(h: Pair, m: i64) -> usize {
    let mut actual = BTreeSet::new();
    let hc = conjugate(h);
    for x in 0..m {
        for y in 0..m {
            let z = (x, y);
            let (a, b) = product(h, z);
            let (c, d) = product(hc, z);
            if [a, b, c, d].iter().all(|v| v % m == 0) {
                actual.insert(z);
            }
        }
    }
    let size = policy::kernel_size(norm(h).unsigned_abs(), m as u64);
    let expected: BTreeSet<_> = (0..i64::from(size))
        .map(|t| ((2 * t * (m / 5)) % m, t * (m / 5) % m))
        .collect();
    assert_eq!(actual, expected);
    assert_eq!(
        actual
            .iter()
            .map(|&z| act(M, z, m))
            .collect::<BTreeSet<_>>(),
        actual
    );
    (m * m) as usize
}

pub fn primitive() -> Value {
    assert_eq!(product((-1, 2), (-1, 2)), (5, 0));
    let (mut pairs, mut ramified) = (0, 0);
    let mut chosen = Vec::new();
    for c in -40i64..=40 {
        for d in -40i64..=40 {
            if gcd(c, d) != 1 {
                continue;
            }
            pairs += 1;
            ramified += usize::from(check_decoder((c, d)));
            if chosen.len() < 24 && c.abs().max(d.abs()) <= 4 {
                chosen.push((c, d));
            }
        }
    }
    chosen.extend([(-1, 2), (2, 1), (7, 1), (8, 5), (1, 0), (0, 1)]);
    let (mut cases, mut states) = (0, 0);
    for h in chosen {
        for m in [2, 3, 5, 10, 15, 25] {
            states += kernel(h, m);
            cases += 1;
        }
    }
    json!({"primitive_pairs":pairs,"ramified_pairs":ramified,"exact_decoder_checks":pairs,
           "modular_kernel_cases":cases,"enumerated_kernel_states":states})
}

pub fn observation() -> Value {
    let delta = [[-1, 2], [2, 1]];
    assert_eq!(matrix_product(delta, delta), [[5, 0], [0, 5]]);
    assert_eq!(matrix_product(delta, [[0, 1], [1, 0]]), C);
    assert_eq!(matrix_product(C, W), matrix_product(M, C));
    let mut cases = 0;
    for m in 2..=80 {
        let mut fibres: BTreeMap<Pair, Vec<Pair>> = BTreeMap::new();
        for x in 0..m {
            for y in 0..m {
                let z = (x, y);
                let image = act(C, z, m);
                assert_eq!(act(C, act(W, z, m), m), act(M, image, m));
                fibres.entry(image).or_default().push(z);
            }
        }
        let size = gcd(5, m) as usize;
        for (image, fibre) in fibres {
            assert_eq!(fibre.len(), size);
            if size == 5 {
                assert_eq!((2 * image.0 + image.1) % 5, 0);
                assert_eq!(
                    fibre.iter().map(|z| z.0 / (m / 5)).collect::<BTreeSet<_>>(),
                    (0..5).collect()
                );
                if m % 25 == 0 {
                    assert_eq!(
                        fibre
                            .iter()
                            .map(|z| (z.0 % 5, z.1 % 5))
                            .collect::<BTreeSet<_>>()
                            .len(),
                        1
                    );
                }
            } else {
                assert_eq!(act(C, fibre[0], m), image);
            }
        }
        cases += 1;
    }
    json!({"moduli":cases,"highest_digit_phase_checked":true,"lowest_mod5_readout_failure_checked":true})
}
