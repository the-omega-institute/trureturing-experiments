//! Exhaustive small-cycle checks for the sharp retained-record bounds.
use std::collections::HashMap;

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

fn deletion_threshold(bound: usize) -> usize {
    match bound {
        1 => 1,
        2 => 4,
        even if even % 2 == 0 => 3 * bound - 1,
        _ => 3 * bound + 1,
    }
}

fn canonical_cycle(word: usize, period: usize) -> (usize, u64) {
    let primitive = (1..=period)
        .find(|&q| (0..period).all(|i| bit(word, period, i) == bit(word, period, i + q)))
        .unwrap();
    let phase = (0..primitive)
        .map(|start| {
            (0..primitive).fold(0, |v, i| v | ((bit(word, period, start + i) as u64) << i))
        })
        .min()
        .unwrap();
    (primitive, phase)
}

fn check_small_deletions(bound: usize, duration: usize, unique: bool) {
    let mut by_record = HashMap::new();
    let mut lag_one_collision = false;
    for period in 1..=bound {
        for word in 0..1 << period {
            let cycle = canonical_cycle(word, period);
            let numerator = mismatch_numerator(word, period, 1);
            let original = prefix_value(word, period, duration);
            for deletion in 0..duration {
                let low_mask = (1 << deletion) - 1;
                let record = (original & low_mask) | ((original >> 1) & !low_mask);
                let (previous_cycle, previous_numerator, previous_period) = *by_record
                    .entry(record)
                    .or_insert((cycle, numerator, period));
                if unique {
                    assert_eq!(previous_cycle, cycle, "bound={bound}, duration={duration}");
                } else {
                    lag_one_collision |= previous_numerator * period != numerator * previous_period;
                }
            }
        }
    }
    if !unique {
        assert!(lag_one_collision, "bound={bound}, duration={duration}");
    }
}

fn check_singleton_witness(bound: usize) {
    let duration = 3 * bound - 2;
    let retained_marks = |period, mark, deletion| {
        (0..duration)
            .filter(|&i| i != deletion)
            .enumerate()
            .filter_map(|(rank, i)| (i % period == mark).then_some(rank))
            .collect::<Vec<_>>()
    };
    assert_eq!(
        retained_marks(bound, bound - 1, bound),
        [bound - 1, 2 * bound - 2]
    );
    assert_eq!(retained_marks(bound - 1, 1, 1), [bound - 1, 2 * bound - 2]);
    assert_eq!(deletion_threshold(bound), duration + 1);
}

fn main() {
    for bound in 2..=9 {
        for misses in 0..=5 {
            check_distances(bound, misses);
            check_boundary(bound, misses);
        }
    }
    for bound in 2..=11 {
        let duration = deletion_threshold(bound);
        check_small_deletions(bound, duration - 1, false);
        check_small_deletions(bound, duration, true);
        check_small_deletions(bound, duration + 1, true);
    }
    check_singleton_witness(3644);
    println!("One-deletion thresholds checked for all periods up to 11 and a witness at 3644");
    assert_eq!(2 * 3644 - 2, 7286);
    assert_eq!(2 * 3644, 7288);
    assert_eq!(3 * 3644, 10932);
    println!(
        "All cyclic words of period at most 9, distances 1 through 6 and sharp examples passed"
    );
}
