//! Exhaustive small-cycle checks for the sharp retained-record bounds.
fn mismatch_numerator(word: usize, period: usize, lag: usize) -> usize {
    (0..period)
        .filter(|&t| bit(word, period, t) != bit(word, period, t + lag))
        .count()
}

fn bit(word: usize, period: usize, address: usize) -> usize {
    (word >> (address % period)) & 1
}

fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn prefix_value(word: usize, period: usize, length: usize) -> u64 {
    (0..length).fold(0, |left, t| left | ((bit(word, period, t) as u64) << t))
}

fn check_distances(bound: usize, errors_and_erasures: usize) {
    let length = if errors_and_erasures == 0 {
        2 * bound - 2
    } else {
        (errors_and_erasures + 1) * bound
    };
    let prefixes: Vec<_> = (1..=bound)
        .map(|p| {
            (0..1 << p)
                .map(|a| prefix_value(a, p, length))
                .collect::<Vec<_>>()
        })
        .collect();

    for p in 1..=bound {
        for q in 1..=p {
            let width = p * q / gcd(p, q);
            for (a, &left) in prefixes[p - 1].iter().enumerate() {
                for (b, &right) in prefixes[q - 1].iter().enumerate() {
                    let distance = (left ^ right).count_ones() as usize;
                    if distance <= errors_and_erasures {
                        assert!((0..width).all(|t| bit(a, p, t) == bit(b, q, t)));
                    }
                }
            }
        }
    }
}

fn check_boundary(bound: usize, misses: usize) {
    let mark = 1 << (bound - 2);
    let left = prefix_value(mark, bound, 2 * bound - 3);
    let right = prefix_value(mark, bound - 1, 2 * bound - 3);
    assert_eq!(left, right);
    assert_ne!(
        mismatch_numerator(mark, bound, 1) * (bound - 1),
        mismatch_numerator(mark, bound - 1, 1) * bound
    );

    let mark = 1 << (bound - 1);
    let n = (misses + 1) * bound - 1;
    assert_eq!(prefix_value(mark, bound, n).count_ones() as usize, misses);
    assert_eq!(mismatch_numerator(mark, bound, 1), 2);
}

fn main() {
    for bound in 2..=9 {
        for misses in 0..=5 {
            check_distances(bound, misses);
            check_boundary(bound, misses);
        }
    }
    assert_eq!(2 * 3644 - 2, 7286);
    assert_eq!(2 * 3644, 7288);
    assert_eq!(3 * 3644, 10932);
    println!(
        "All cyclic words of period at most 9, distances 1 through 6 and sharp examples passed"
    );
}
